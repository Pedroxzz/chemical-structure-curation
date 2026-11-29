# Chemical Structure Curation

**Version 1.0**

Auditable workflow for conservative curation of chemical structures represented as SMILES. It provides a Python engine ([`src/chemical_curation.py`](src/chemical_curation.py)) and a Google Colab notebook ([`chemical_structure_curation.ipynb`](chemical_structure_curation.ipynb)) and uses RDKit to validate, normalize and compare structures.

[![Open in Google Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1q_DVbyVnUig0R4Azu3OT8ADp6IVCQEl_?usp=sharing)

The workflow is based on the chemical-structure-curation principles discussed by Fourches, Muratov and Tropsha (2010), DOI: [10.1021/ci100176x](https://doi.org/10.1021/ci100176x). It addresses structural data only; it does not curate biological activity data.

> **Scope:** This software applies explicit operational rules and flags uncertain records for human review. It does not establish chemical identity, replace expert review, or demonstrate that a dataset is fit for a particular scientific application.

## What the workflow does

For each input record, the workflow:

1. **Validates the input structure (M1).** Parses the SMILES with RDKit and, when possible, records canonical isomeric SMILES, formula, formal charge and InChIKey. Invalid or missing structures are flagged.
2. **Assesses components (M2).** Examines disconnected fragments, organic components, metals and recognized counterions. It does not select the largest fragment by default. Recognized, charge-balanced salts can produce a parent-structure candidate; ambiguous mixtures and components are flagged for review.
3. **Normalizes conservatively (M3).** Applies RDKit normalization to a copy of the structure. Formula, charge, isotopes and stereochemistry are checked, and normalization must be idempotent. A change that fails a safeguard is sent for manual review.
4. **Identifies candidate structural relationships (M4).** Groups records using exact canonical input structures and candidate relationships based on normalized structures, salt-parent keys, stereochemistry-free keys and tautomer keys.
5. **Assigns a record status (M5).** Labels each record as automatically curated, requiring manual review, or excluded from the curated set.

The workflow does **not** automatically neutralize structures or replace the input with a canonical tautomer. Relationship groups are hypotheses for inspection, not proof that two records represent the same chemical substance. Groups may overlap. No input record is deleted or merged.

## Requirements

The notebook setup cell installs or checks these pinned packages. The same versions are listed in [`requirements.txt`](requirements.txt):

- Python **3.10 or newer**
- RDKit **2025.9.4**
- pandas **2.2.3**
- openpyxl **3.1.5**

The notebook supports **Google Colab** and local **Jupyter/VS Code**. In Colab it uses the built-in upload and download controls; locally it reads the path entered in the upload cell and saves the workbook under `outputs/`. The Python engine can also be run locally from the command line.

## Static project website (GitHub Pages proof of concept)

The static website is in [`docs/index.html`](docs/index.html). It introduces the project and links to the Colab notebook and source repository; it does not run RDKit or process uploaded structures. The chemistry workflow still runs in Colab or in a local Python environment.

To publish this site from the `web` branch:

1. In the GitHub repository, open **Settings → Pages** and set the build/deployment source to **GitHub Actions**.
2. Push the `web` branch. The workflow at [`.github/workflows/pages.yml`](.github/workflows/pages.yml) deploys the contents of `docs/`.
3. After the workflow succeeds, GitHub Pages shows the site URL in the workflow deployment environment and in **Settings → Pages**.

The workflow is configured to run on pushes to `web`; the site is not live until the branch is pushed and Pages is enabled for the repository.

## Input data

Upload exactly one `.xlsx` or `.csv` file in step 2.

Required columns, with exact case:

| Column | Description |
|---|---|
| `ID` | Record identifier |
| `SMILES` | Chemical structure encoded as SMILES |

Example:

```csv
ID,SMILES
CMP001,CCO
CMP002,OCC
```

Additional input columns are retained in the output. Column names must be non-empty and unique; input column names beginning with the reserved prefix `cur_` are not accepted.

Input details:

- CSV files must be UTF-8 (a UTF-8 BOM is accepted), comma-delimited, and have a consistent number of fields per row.
- For Excel files, only the first worksheet is read.
- Store identifiers with leading zeros as text in Excel to prevent Excel from converting them to numbers.
- Duplicate IDs are retained and flagged.
- The implementation limits SMILES strings to 10,000 characters and parsed structures to 500 atoms. Tautomer enumeration is bounded at 256 tautomers and 512 transforms.

## Running the notebook

1. Download or clone the repository. The GitHub notebook preview is for viewing; it does not execute notebook cells.
2. Open [`chemical_structure_curation.ipynb`](chemical_structure_curation.ipynb) in Google Colab or in Jupyter/VS Code.
3. Execute **1. Setup** to install/check dependencies and load the curation engine. No molecules are processed at setup.

### In Google Colab

1. Open the notebook using the **Open in Google Colab** button above. If you do not have edit access, use **File → Save a copy in Drive**.
2. Run **1. Setup** to install/check dependencies and load the curation engine.
3. In **2. Upload dataset**, use the upload control to select one `.xlsx` or `.csv` file.
4. In **3. Run curation**, choose an output basename and whether to generate the full technical report.
5. In **4. Results**, inspect status counts and previews.
6. In **5. Download results**, download the generated workbook.

### In local Jupyter or VS Code

1. Open the notebook from the repository folder and select a Python kernel with permission to install/use the pinned dependencies.
2. In **2. Upload dataset**, set `input_file` to the path of your `.xlsx` or `.csv` file. The default is `data/example_input.csv`; relative paths are resolved from the notebook's working directory.
3. Run **3. Run curation** and **4. Results** as above.
4. In **5. Download results**, the notebook saves the workbook under a unique `outputs/run_*/` folder and displays a file link. Repeated runs create separate folders and preserve earlier results.

Both interfaces validate the input and preview up to five records.

Both modes run all five curation modules and never overwrite the input workbook. In Colab, uploaded data are handled in the notebook runtime; follow institutional data-handling requirements before uploading sensitive or restricted data to a hosted environment.

## Running locally from the command line

Create and activate a virtual environment, then install the pinned dependencies:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

On Windows PowerShell, activate with `.venv\Scripts\Activate.ps1`.

Run the example CSV and write a new output workbook:

```bash
mkdir -p outputs
python src/chemical_curation.py data/example_input.csv outputs/example_curated.xlsx
```

For the detailed technical workbook, add `--full-report`:

```bash
python src/chemical_curation.py data/example_input.csv outputs/example_full_report.xlsx --full-report
```

The output path must not already exist. The program refuses to overwrite an existing file or the input.

Run the test suite with the standard library:

```bash
python -m unittest discover -s tests -v
```

The notebook embeds a copy of the engine so it can run without installing this repository as a package. A test checks that the embedded copy matches `src/chemical_curation.py`; update both from the same source when changing the implementation.

## Interpreting record statuses

| Status | Meaning |
|---|---|
| `AUTOMATICALLY_CURATED` | Passed the implemented rules without flags requiring manual review. This is not an independent confirmation of chemical identity. |
| `MANUAL_REVIEW` | One or more flags or safeguards indicate that a person should inspect the record before downstream use. |
| `EXCLUDED` | Not included in the curated set under the workflow's operational scope or because the structure could not be processed. The original record remains in the output. |

Examples of conditions that can lead to review include missing or repeated IDs, metal-containing organic structures, multiple organic components, ambiguous salts, unspecified stereochemistry, or a normalization safeguard. Invalid or missing SMILES are not silently repaired.

## Output workbooks

### Compact report (default)

The default workbook contains two worksheets:

- **Curation** — original columns plus a record identifier, curated SMILES and InChIKey where available, status, structural class, review reasons, actions, exact-duplicate group and candidate related groups.
- **Summary** — counts by status, structure class, normalization result, flags and relationship type, plus run metadata.

In a `MANUAL_REVIEW` row, a generated curated SMILES is a **candidate**, not an approved structure. Blank generated fields mean that a value was unavailable or not applicable; a blank alone does not establish that the original input is invalid.

### Full technical report (optional)

Enabling `full_report` generates six worksheets:

- `Curated_records`
- `Summary`
- `Relation_groups`
- `Manual_review`
- `Audit_trail`
- `Metadata`

The audit trail records decisions and before/after values by processing stage. Metadata records software versions, input and engine SHA-256 hashes, run time, policy parameters and the methodological reference. Preserve the full report when detailed review or reproducibility evidence is needed.

## Curation policy and limitations

- Counterion recognition uses an explicit, conservative list and is not exhaustive.
- The workflow does not automatically choose a largest fragment, neutralize a structure, or replace it with a canonical tautomer.
- Salt-parent, stereo-free, tautomeric and normalized-structure matches are candidate relationships; they must not be interpreted as definitive identity matches.
- The status `AUTOMATICALLY_CURATED` means only that the record passed this implementation's programmed rules. It is not a guarantee of chemical correctness or suitability for QSAR, regulatory, clinical or other downstream use.
- Manual review should be performed by a suitably qualified person, using the original structure and the accompanying flags and audit information.

## Reproducibility and validation

The full report records the input-file hash, embedded engine hash, timestamp and dependency versions. These details help identify the exact input and software configuration used for a run; they do not, on their own, constitute a validation study.

Before using the workflow in a research publication, validate it on a documented test set that includes, at minimum, valid and invalid SMILES, missing and repeated IDs, salts, mixtures, inorganic structures, metals, stereochemical cases, tautomers and duplicate structures. Record expected outcomes, actual outcomes, software environment and any discrepancies. The included automated tests are software regression checks, not a chemical benchmarking or scientific validation study. Do not describe the implementation as scientifically validated unless such validation has been performed and reported.

## Project status, citation and license

This repository is being prepared for public release. The copyright holders and project contributors must decide and approve the software license before publication. **No license has been selected yet**, so do not assume that reuse, modification or redistribution is permitted. A `CITATION.cff` should also be added after the project authorship and preferred citation details are confirmed.

## Reference

Fourches, D., Muratov, E., & Tropsha, A. (2010). Trust, But Verify: On the Importance of Chemical Structure Curation in Cheminformatics and QSAR Modeling Research. *Journal of Chemical Information and Modeling, 50*(7), 1189–1204. [https://doi.org/10.1021/ci100176x](https://doi.org/10.1021/ci100176x).
