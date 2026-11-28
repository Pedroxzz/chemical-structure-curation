"""Auditable chemical structure curation, version 1.0.
Methodological basis: Fourches, Muratov & Tropsha (2010), doi:10.1021/ci100176x.
Only structural data; no biological curation. Python >=3.10.
"""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys
import pandas as pd
import openpyxl
from rdkit import Chem, rdBase
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize as ms

VERSION = '1.0'
AUTO, EXCLUDE, REVIEW = 'AUTOMATICALLY_CURATED', 'EXCLUDED', 'MANUAL_REVIEW'
# Conservative, explicit list of disconnected inorganic counterions (not exhaustive).
COUNTERIONS_RAW = ('[Li+]', '[Na+]', '[K+]', '[Mg+2]', '[Ca+2]', '[Cl-]', '[Br-]', '[I-]', '[F-]', '[NH4+]', '[O-][N+](=O)[O-]', 'O=S(=O)([O-])[O-]', 'O=S(=O)(O)[O-]', 'O=P([O-])([O-])O', 'O=P([O-])(O)O')
NONMETALS = {1,5,6,7,8,9,14,15,16,17,32,33,34,35,52,53,85}
MAX_SMILES = 10000
MAX_ATOMS = 500
MAX_TAUTOMERS = 256
MAX_TRANSFORMS = 512
PREFIX = 'cur_'


def canonical(m):
    return Chem.MolToSmiles(m, canonical=True, isomericSmiles=True)


def parse(s):
    p = Chem.SmilesParserParams(); p.parseName = False; p.allowCXSMILES = False
    p.removeHs = True
    return Chem.MolFromSmiles(s, p)


COUNTERIONS = frozenset(canonical(parse(s)) for s in COUNTERIONS_RAW)
INORGANIC_C = frozenset(canonical(parse(s)) for s in ('O=C=O','[C-]#[O+]','[C-]#N','O=C([O-])[O-]','O=C(O)[O-]','O=C(O)O','N#C[H]'))


def charge(m): return Chem.GetFormalCharge(m)
def formula(m): return rdMolDescriptors.CalcMolFormula(m, separateIsotopes=True)
def isotopes(m): return Counter((a.GetAtomicNum(),a.GetIsotope()) for a in m.GetAtoms() if a.GetIsotope())
def contains_metal(m): return any(a.GetAtomicNum() not in NONMETALS and a.GetAtomicNum()!=0 for a in m.GetAtoms())
def organic(m): return any(a.GetAtomicNum()==6 for a in m.GetAtoms()) and canonical(m) not in INORGANIC_C

def stereo(m):
    return tuple((str(s.type), str(s.specified)) for s in Chem.FindPotentialStereo(m))

def defined_stereo(m):
    return any(a.GetChiralTag()!=Chem.ChiralType.CHI_UNSPECIFIED for a in m.GetAtoms()) or any(b.GetStereo() not in (Chem.BondStereo.STEREONONE,Chem.BondStereo.STEREOANY) for b in m.GetBonds())


def inchikey(m):
    try: return Chem.MolToInchiKey(m) or ''
    except Exception: return ''


def uncharged_key(m):
    n=ms.Uncharger().uncharge(Chem.Mol(m)); Chem.SanitizeMol(n)
    return canonical(n) if charge(n)==0 and isotopes(n)==isotopes(m) and (not defined_stereo(m) or canonical(n)==canonical(m)) else ''


def tautomer_key(m):
    # Relations only; avoid losing defined stereo, isotope labels, or charge distinctions.
    if defined_stereo(m) or isotopes(m): return '', 'TAUTOMER_SKIPPED_STEREO_OR_ISOTOPE'
    e=ms.TautomerEnumerator(); e.SetMaxTautomers(MAX_TAUTOMERS); e.SetMaxTransforms(MAX_TRANSFORMS)
    res=e.Enumerate(m)
    if res.status != ms.TautomerEnumeratorStatus.Completed: return '', 'TAUTOMER_ENUMERATION_INCOMPLETE'
    t=e.PickCanonical(res)
    if formula(t)!=formula(m) or charge(t)!=charge(m): return '', 'TAUTOMER_INVARIANT_FAILED'
    return canonical(t), ''


FIELDS = ['uid','id_original','smiles_original','m1_status','canonical_input','inchikey_input','formula_input','charge_input',
          'm2_class','fragments','removed_counterions','parent_candidate','m3_status','normalization_input','canonical_curated',
          'inchikey_curated','formula_curated','charge_curated','stereo_input','stereo_curated','neutral_candidate','tautomer_key',
          'stereo_free_key','salt_relation_key','aromatic_atoms_input','aromatic_atoms_curated','exact_group','standard_group','salt_parent_group','stereo_group','tautomer_group','status','flags','actions']
RELATIONS = ('exact','standard','salt_parent','stereo','tautomer')


def process_record(raw, uid, duplicate_id=False):
    r={PREFIX+k:'' for k in FIELDS}; flags=[]; actions=[]; audit=[]
    def put(**kw): r.update({PREFIX+k:v for k,v in kw.items()})
    def get(k): return r[PREFIX+k]
    def log(stage, decision, before='', after='', reason=''):
        audit.append(dict(uid=uid, stage=stage, decision=decision, before=before, after=after, reason=reason))
    def finish(status):
        if status==AUTO and flags: status=REVIEW
        put(status=status,flags=';'.join(dict.fromkeys(flags)),actions=';'.join(actions))
        for stage in ('M1','M2','M3'):
            if not any(a['stage']==stage for a in audit): log(stage,'NOT_PROCESSED',reason='Blocked by earlier stage')
        return r,audit
    idval=raw.get('ID'); text=raw.get('SMILES'); original='' if text is None else str(text)
    put(uid=uid,id_original='' if idval is None else str(idval),smiles_original=original)
    if idval is None or not str(idval).strip(): flags.append('MISSING_ID')
    if duplicate_id: flags.append('REPEATED_ID')
    s=original.strip()
    if not s or len(s)>MAX_SMILES or any(c.isspace() for c in s):
        reason='MISSING_SMILES' if not s else 'SMILES_LIMIT_OR_INTERNAL_WHITESPACE'
        flags.append(reason); put(m1_status='INVALID'); log('M1','INVALID',original,reason=reason); return finish(EXCLUDE if not s else REVIEW)
    try:
        m=parse(s)
        if m is None or m.GetNumAtoms()==0: raise ValueError('RDKit rejected SMILES')
        can=canonical(m); put(m1_status='VALID',canonical_input=can,inchikey_input=inchikey(m),formula_input=formula(m),charge_input=charge(m))
        if s!=original: actions.append('TRIM_WHITESPACE')
        if can!=s: actions.append('CANONICAL_SMILES_REPRESENTATION')
        log('M1','VALID',original,can)
        if m.GetNumAtoms()>MAX_ATOMS: flags.append('ATOM_LIMIT'); return finish(REVIEW)
        if any(a.GetAtomicNum()==0 or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in m.GetAtoms()):
            flags.append('DUMMY_ATOM_MAP_OR_RADICAL'); return finish(REVIEW)
    except Exception as exc:
        flags.append('PARSE_OR_SANITIZATION_FAILED'); put(m1_status='INVALID'); log('M1','INVALID',original,reason=str(exc)); return finish(EXCLUDE)
    # M2: no largest-fragment heuristic. Only an explicitly recognized, balanced salt is eligible.
    try:
        frags=Chem.GetMolFrags(m,asMols=True,sanitizeFrags=True); fc=[canonical(f) for f in frags]
        put(fragments=json.dumps(fc,ensure_ascii=False))
        org=[i for i,f in enumerate(frags) if organic(f)]
        parent=m
        if not org:
            put(m2_class='INORGANIC_OR_NO_ORGANIC_COMPONENT'); flags.append('OUT_OF_ORGANIC_SCOPE'); log('M2','EXCLUDED',can,reason='No organic component by operational rule'); return finish(EXCLUDE)
        if any(contains_metal(frags[i]) for i in org):
            put(m2_class='METAL_CONTAINING_ORGANIC'); flags.append('METAL_CONTAINING_ORGANIC'); log('M2','REVIEW',can,reason='Metal-containing carbon fragment'); return finish(REVIEW)
        if len(org)>1:
            put(m2_class='MULTIPLE_ORGANIC_COMPONENTS'); flags.append('MULTIPLE_ORGANIC_COMPONENTS'); log('M2','REVIEW',can,reason='Mixture, organic salt or repeated component'); return finish(REVIEW)
        if len(frags)>1:
            i=org[0]; parent=frags[i]; others=[f for j,f in enumerate(frags) if j!=i]
            if charge(parent)==0 or charge(m)!=0 or not all(canonical(f) in COUNTERIONS and charge(f)*charge(parent)<0 for f in others):
                put(m2_class='AMBIGUOUS_MULTICOMPONENT'); flags.append('AMBIGUOUS_MULTICOMPONENT'); log('M2','REVIEW',can,reason='Unlisted/neutral fragment or nonbalanced charges'); return finish(REVIEW)
            put(m2_class='RECOGNIZED_SALT',removed_counterions=json.dumps([canonical(f) for f in others]),parent_candidate=canonical(parent)); flags.append('SALT_PARENT_CANDIDATE'); actions.append('EXTRACT_PARENT_CANDIDATE'); log('M2','PARENT_CANDIDATE',can,canonical(parent),'Recognized charge-balanced counterions; not identity confirmation')
        else:
            put(m2_class='SINGLE_ORGANIC'); log('M2','ELIGIBLE',can,can)
    except Exception as exc:
        flags.append('COMPONENT_PROCESSING_FAILED'); log('M2','ERROR',can,reason=str(exc)); return finish(REVIEW)
    # M3: normalize a copy; do not auto-neutralize or canonicalize tautomers.
    before=canonical(parent); put(normalization_input=before,stereo_input=json.dumps(stereo(parent)),aromatic_atoms_input=sum(a.GetIsAromatic() for a in parent.GetAtoms()))
    try:
        n=ms.Normalizer().normalize(Chem.Mol(parent)); Chem.SanitizeMol(n); Chem.AssignStereochemistry(n,cleanIt=True,force=True)
        after=canonical(n)
        if (formula(n)!=formula(parent) or charge(n)!=charge(parent) or isotopes(n)!=isotopes(parent)
            or Counter(stereo(n))!=Counter(stereo(parent)) or (defined_stereo(parent) and before!=after)):
            flags.append('NORMALIZATION_INVARIANT_OR_STEREO_REVIEW'); put(m3_status='BLOCKED'); log('M3','REVIEW',before,after,'Formula, charge, isotope or stereo safeguard'); return finish(REVIEW)
        if canonical(ms.Normalizer().normalize(Chem.Mol(n)))!=after:
            flags.append('NORMALIZATION_NOT_IDEMPOTENT'); put(m3_status='BLOCKED'); log('M3','REVIEW',before,after,'Second normalization differs'); return finish(REVIEW)
        put(m3_status='NORMALIZED' if before!=after else 'UNCHANGED',canonical_curated=after,inchikey_curated=inchikey(n),formula_curated=formula(n),charge_curated=charge(n),stereo_curated=json.dumps(stereo(n)),aromatic_atoms_curated=sum(a.GetIsAromatic() for a in n.GetAtoms()))
        if before!=after: actions.append('RDKIT_NORMALIZATION')
        if not get('inchikey_curated'): flags.append('INCHIKEY_UNAVAILABLE')
        if any(v=='Unspecified' for _,v in stereo(n)): flags.append('UNSPECIFIED_STEREO')
        log('M3',get('m3_status'),before,after)
    except Exception as exc:
        flags.append('NORMALIZATION_FAILED'); put(m3_status='ERROR'); log('M3','ERROR',before,reason=str(exc)); return finish(REVIEW)
    # Keys are hypotheses, not chemical identity. Keep charged structure as canonical_curated.
    try:
        neutral=uncharged_key(n); put(neutral_candidate=neutral,salt_relation_key=neutral or after); copy=Chem.Mol(n); Chem.RemoveStereochemistry(copy); put(stereo_free_key=canonical(copy))
        tkey,note=tautomer_key(n); put(tautomer_key=tkey)
        if note and note!='TAUTOMER_SKIPPED_STEREO_OR_ISOTOPE': flags.append(note)
        if note: log('M3',note,after)
    except Exception as exc:
        flags.append('RELATION_KEY_FAILED'); log('M3','RELATION_KEY_ERROR',after,reason=str(exc))
    return finish(AUTO)


def read_input(path):
    path=Path(path)
    if path.suffix.lower()=='.csv':
        # UTF-8, comma-delimited; no automatic missing-value inference or ID conversion.
        import csv
        with path.open(encoding='utf-8-sig',newline='') as f:
            reader=csv.reader(f); header=next(reader,[]); rows=list(reader)
        if any(len(row)!=len(header) for row in rows): raise ValueError('CSV rows have inconsistent field counts')
    elif path.suffix.lower()=='.xlsx':
        wb=openpyxl.load_workbook(path,read_only=True,data_only=False)
        try:
            values=wb.worksheets[0].values; header=list(next(values,())); rows=list(values)
        finally: wb.close()
        # Excel blank formatted trailing columns/rows are not records.
        while header and header[-1] is None: header.pop()
        if any(any(v is not None for v in row[len(header):]) for row in rows): raise ValueError('Data beyond header')
        rows=[list(row[:len(header)]) for row in rows]
        while rows and all(v is None for v in rows[-1]): rows.pop()
    else: raise ValueError('Input must be .xlsx or UTF-8 .csv')
    if any(not isinstance(h,str) or not h.strip() for h in header): raise ValueError('Blank or invalid header')
    if len(set(header))!=len(header): raise ValueError('Duplicate column names')
    if not {'ID','SMILES'}.issubset(header): raise ValueError('Required columns: ID and SMILES (case-sensitive)')
    if any(h.startswith(PREFIX) for h in header): raise ValueError('Reserved column prefix cur_')
    return pd.DataFrame(rows,columns=header,dtype=object)


def curate(df):
    if not {'ID','SMILES'}.issubset(df.columns) or df.columns.duplicated().any() or any(str(c).startswith(PREFIX) for c in df.columns): raise ValueError('Invalid input schema')
    df=df.astype(object).where(pd.notna(df),None).reset_index(drop=True)
    raw=df.to_dict('records'); ids=Counter(str(x['ID']).strip() for x in raw if x['ID'] is not None and str(x['ID']).strip())
    results=[]; audit=[]
    for i,x in enumerate(raw,1):
        r,a=process_record(x,f'R{i:08d}',ids[str(x['ID']).strip()]>1); results.append(r); audit.extend(a)
    relations=[]
    def group(kind,keyfield,predicate):
        buckets=defaultdict(list)
        for r in results:
            k=r[PREFIX+keyfield]
            if k: buckets[k].append(r)
        for k,members in sorted(buckets.items()):
            if len(members)<2 or not predicate(members): continue
            gid=kind.upper()+'_'+sha256(k.encode()).hexdigest()[:20]
            for r in members:
                r[PREFIX+kind+'_group']=gid
                relations.append(dict(relation=kind,group=gid,key=k,uid=r['cur_uid'],ID=r['cur_id_original'],canonical_input=r['cur_canonical_input'],canonical_curated=r['cur_canonical_curated']))
    distinct=lambda members,field: len({r[PREFIX+field] for r in members})>1
    group('exact','canonical_input',lambda m: True)
    group('standard','canonical_curated',lambda m: distinct(m,'canonical_input'))
    group('salt_parent','salt_relation_key',lambda m: any(r['cur_m2_class']=='RECOGNIZED_SALT' for r in m) and any(r['cur_m2_class']=='SINGLE_ORGANIC' for r in m))
    group('stereo','stereo_free_key',lambda m: distinct(m,'canonical_curated'))
    group('tautomer','tautomer_key',lambda m: distinct(m,'canonical_curated'))
    for r in results:
        gids={k:r[PREFIX+k+'_group'] for k in RELATIONS if r[PREFIX+k+'_group']}
        audit.append(dict(uid=r['cur_uid'],stage='M4',decision='RELATIONS_FOUND' if gids else 'NO_RELATION_FOUND',before=r['cur_canonical_input'],after=r['cur_canonical_curated'],reason=json.dumps(gids)))
        audit.append(dict(uid=r['cur_uid'],stage='M5',decision=r['cur_status'],before=r['cur_smiles_original'],after=r['cur_canonical_curated'],reason=r['cur_flags']))
    final=pd.concat([df,pd.DataFrame(results,columns=[PREFIX+k for k in FIELDS])],axis=1)
    rel=pd.DataFrame(relations,columns=['relation','group','key','uid','ID','canonical_input','canonical_curated'])
    aud=pd.DataFrame(audit,columns=['uid','stage','decision','before','after','reason'])
    if len(final)!=len(df) or not final['cur_uid'].is_unique: raise RuntimeError('Record conservation invariant failed')
    if not set(rel['uid']).issubset(set(final['cur_uid'])): raise RuntimeError('Orphan relation')
    if len(final) and (not set(final['cur_status']).issubset({AUTO,REVIEW,EXCLUDE}) or (final.loc[final.cur_status==AUTO,'cur_canonical_curated']=='').any()): raise RuntimeError('Invalid final status')
    summary=[('total','records',len(final))]
    for field in ('cur_status','cur_m2_class','cur_m3_status'):
        summary.extend((field,str(k or 'NOT_PROCESSED'),int(v)) for k,v in final[field].value_counts().items())
    for kind in RELATIONS:
        sub=rel[rel.relation==kind]; summary.extend([('relation_groups',kind,sub.group.nunique()),('relation_records',kind,sub.uid.nunique())])
    for k,v in sorted(Counter(flag for r in results for flag in r['cur_flags'].split(';') if flag).items()): summary.append(('flag',k,v))
    return {'curated_records':final,'summary':pd.DataFrame(summary,columns=['category','label','count']), 'relation_groups':rel,'manual_review':final[final.cur_status==REVIEW].copy(),'audit_trail':aud}


def compact_report(tables):
    """Project the complete internal results onto the publication-oriented report.

    Exact duplicates and candidate relationships are separate fields. Related
    groups retain their type prefixes; no record is dropped or merged.
    """
    r = tables['curated_records']
    columns = [c for c in r.columns if not c.startswith(PREFIX)]
    columns = ['ID', 'SMILES'] + [c for c in columns if c not in ('ID', 'SMILES')]
    compact = r[columns].copy()
    selected = {
        'cur_uid': 'cur_record_id',
        'cur_canonical_curated': 'cur_SMILES',
        'cur_inchikey_curated': 'cur_InChIKey',
        'cur_status': 'cur_status',
        'cur_m2_class': 'cur_structure_class',
        'cur_flags': 'cur_review_reasons',
        'cur_actions': 'cur_actions',
        'cur_exact_group': 'cur_exact_duplicate_group',
    }
    for source, target in selected.items():
        compact[target] = r[source]
    relation_fields = ['cur_' + k + '_group' for k in RELATIONS if k != 'exact']
    compact['cur_related_groups'] = [
        '; '.join(str(value) for value in row if value)
        for row in r[relation_fields].itertuples(index=False, name=None)
    ]
    stats = tables['summary'].rename(columns={'label':'item', 'count':'value'})
    metadata = tables['metadata'].rename(columns={'key':'item'}).assign(category='metadata')
    summary = pd.concat([stats, metadata[['category','item','value']]], ignore_index=True)
    return {'Curation': compact, 'Summary': summary}


def run(input_path,output_path, *, full_report=False):
    src=Path(input_path); dest=Path(output_path)
    if src.resolve()==dest.resolve() or dest.exists(): raise FileExistsError('Output must be a new path; never overwrite input or existing output')
    if dest.suffix.lower()!='.xlsx': raise ValueError('Output must be .xlsx')
    digest=sha256(src.read_bytes()).hexdigest(); tables=curate(read_input(src))
    if sha256(src.read_bytes()).hexdigest()!=digest: raise RuntimeError('Input changed during execution')
    meta={'pipeline_version':VERSION,'report_format':'full' if full_report else 'compact','source_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),'python':platform.python_version(),'rdkit':rdBase.rdkitVersion,'pandas':pd.__version__,'openpyxl':openpyxl.__version__,'input_file':src.name,'input_sha256':digest,'timestamp_utc':datetime.now(timezone.utc).isoformat(),'policy':'conservative; no record deletion; no automatic neutralization or tautomer replacement','counterions':json.dumps(sorted(COUNTERIONS)),'inorganic_carbon_examples':json.dumps(sorted(INORGANIC_C)),'max_smiles':MAX_SMILES,'max_atoms':MAX_ATOMS,'max_tautomers':MAX_TAUTOMERS,'max_transforms':MAX_TRANSFORMS,'input_sheet':'first sheet for XLSX','reference':'10.1021/ci100176x'}
    tables['metadata']=pd.DataFrame(meta.items(),columns=['key','value'])
    exported = ({'Curated_records':tables['curated_records'], 'Summary':tables['summary'],
                 'Relation_groups':tables['relation_groups'], 'Manual_review':tables['manual_review'],
                 'Audit_trail':tables['audit_trail'], 'Metadata':tables['metadata']}
                if full_report else compact_report(tables))
    # Preflight Excel limits. Explicit string typing prevents formula execution in exported XLSX.
    for name,t in exported.items():
        if len(t)+1>1048576 or len(t.columns)>16384: raise ValueError(f'Excel dimensions exceeded: {name}')
        if any(isinstance(x,str) and len(x)>32767 for x in t.columns) or any(isinstance(x,str) and len(x)>32767 for row in t.itertuples(index=False,name=None) for x in row): raise ValueError(f'Excel string limit exceeded: {name}')
    wb=openpyxl.Workbook(); wb.remove(wb.active)
    for name,t in exported.items():
        ws=wb.create_sheet(name); ws.freeze_panes='A2'
        from itertools import chain
        for ri,row in enumerate(chain([tuple(t.columns)],t.itertuples(index=False,name=None)),1):
            ws.append([None if pd.isna(v) else v for v in row])
            for ci,v in enumerate(row,1):
                if isinstance(v,str): ws.cell(ri,ci).data_type='s'
        ws.auto_filter.ref=ws.dimensions
        from openpyxl.styles import Font, Alignment
        from openpyxl.utils import get_column_letter
        for cell in ws[1]:
            cell.font=Font(bold=True, color="000000")
            cell.alignment=Alignment(wrap_text=True,vertical='center')
        ws.row_dimensions[1].height=30
        for ci,col in enumerate(t.columns,1):
            width= min(42,max(13,len(str(col))+2))
            ws.column_dimensions[get_column_letter(ci)].width=width
    # Exclusive creation ensures even a concurrently created file is not overwritten.
    handle=dest.open('xb')
    try:
        with handle: wb.save(handle)
    except Exception:
        dest.unlink(missing_ok=True)
        raise
    return exported


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('input'); p.add_argument('output'); p.add_argument('--full-report',action='store_true'); args=p.parse_args()
    tables=run(args.input,args.output,full_report=args.full_report); print(tables['Summary'].to_string(index=False))

if __name__=='__main__':
    main()
