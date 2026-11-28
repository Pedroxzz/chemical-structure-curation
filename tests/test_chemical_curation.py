import ast
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import chemical_curation as curation


class CurationTests(unittest.TestCase):
    def test_notebook_engine_matches_source_module(self):
        notebook = json.loads(
            (ROOT / "chemical_structure_curation.ipynb").read_text(
                encoding="utf-8"
            )
        )
        self.assertNotIn("provenance", notebook.get("metadata", {}).get("colab", {}))
        for cell in notebook["cells"]:
            if cell.get("cell_type") == "code":
                self.assertIsNone(cell.get("execution_count"))
                self.assertEqual(cell.get("outputs"), [])
                self.assertNotIn("outputId", cell.get("metadata", {}))
        setup = "".join(notebook["cells"][1]["source"])
        assignment = next(
            line for line in setup.splitlines() if line.startswith("module_bytes =")
        )
        embedded_source = ast.literal_eval(assignment.split("=", 1)[1].strip())
        self.assertEqual(embedded_source, (ROOT / "src" / "chemical_curation.py").read_bytes())

    def test_notebook_upload_and_download_work_in_local_jupyter(self):
        notebook = json.loads(
            (ROOT / "chemical_structure_curation.ipynb").read_text(
                encoding="utf-8"
            )
        )
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            (temporary / "data").mkdir()
            workspace = temporary / "workspace"
            workspace.mkdir()
            (temporary / "data" / "example_input.csv").write_bytes(
                (ROOT / "data" / "example_input.csv").read_bytes()
            )
            namespace = {"engine": curation, "workspace": workspace}
            old_cwd = Path.cwd()
            try:
                os.chdir(temporary)
                exec("".join(notebook["cells"][2]["source"]), namespace)
                self.assertFalse(namespace["IS_COLAB"])
                self.assertEqual(
                    len(namespace["preview"]),
                    len(curation.read_input(ROOT / "data" / "example_input.csv")),
                )
                exec("".join(notebook["cells"][3]["source"]), namespace)
                first_output = namespace["output_path"]
                self.assertTrue(first_output.is_file())
                self.assertEqual(first_output.parent.parent, temporary / "outputs")
                exec("".join(notebook["cells"][3]["source"]), namespace)
                second_output = namespace["output_path"]
                self.assertTrue(second_output.is_file())
                self.assertNotEqual(first_output, second_output)
                self.assertTrue(first_output.is_file())
                exec("".join(notebook["cells"][5]["source"]), namespace)
            finally:
                os.chdir(old_cwd)

    def test_equivalent_smiles_share_exact_group_without_merging_records(self):
        source = pd.DataFrame(
            [{"ID": "A", "SMILES": "CCO"}, {"ID": "B", "SMILES": "OCC"}]
        )
        result = curation.curate(source)["curated_records"]
        self.assertEqual(len(result), 2)
        self.assertEqual(result["cur_status"].tolist(), [curation.AUTO, curation.AUTO])
        self.assertEqual(result.loc[0, "cur_exact_group"], result.loc[1, "cur_exact_group"])

    def test_invalid_and_missing_smiles_are_excluded_but_retained(self):
        source = pd.DataFrame(
            [
                {"ID": "INVALID", "SMILES": "not-a-smiles"},
                {"ID": "MISSING", "SMILES": ""},
            ]
        )
        result = curation.curate(source)["curated_records"]
        self.assertEqual(len(result), 2)
        self.assertEqual(result["cur_status"].tolist(), [curation.EXCLUDE, curation.EXCLUDE])

    def test_mixture_and_recognized_salt_are_flagged_for_review(self):
        source = pd.DataFrame(
            [
                {"ID": "MIX", "SMILES": "CCO.CCC"},
                {"ID": "SALT", "SMILES": "CC(=O)[O-].[Na+]"},
            ]
        )
        result = curation.curate(source)["curated_records"]
        self.assertEqual(result["cur_status"].tolist(), [curation.REVIEW, curation.REVIEW])
        self.assertIn("MULTIPLE_ORGANIC_COMPONENTS", result.loc[0, "cur_flags"])
        self.assertIn("SALT_PARENT_CANDIDATE", result.loc[1, "cur_flags"])

    def test_repeated_identifiers_are_flagged_for_review(self):
        source = pd.DataFrame(
            [{"ID": "DUP", "SMILES": "CCO"}, {"ID": "DUP", "SMILES": "CCC"}]
        )
        result = curation.curate(source)["curated_records"]
        self.assertEqual(result["cur_status"].tolist(), [curation.REVIEW, curation.REVIEW])
        self.assertTrue(result["cur_flags"].str.contains("REPEATED_ID").all())

    def test_run_writes_compact_workbook_without_overwriting_input(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            input_path = temporary / "input.csv"
            output_path = temporary / "output.xlsx"
            input_path.write_text("ID,SMILES\nCMP001,CCO\n", encoding="utf-8")
            original_input = input_path.read_bytes()

            tables = curation.run(input_path, output_path)

            self.assertEqual(input_path.read_bytes(), original_input)
            self.assertTrue(output_path.is_file())
            self.assertEqual(list(tables), ["Curation", "Summary"])
            self.assertEqual(len(tables["Curation"]), 1)
            workbook = load_workbook(output_path, read_only=True)
            try:
                self.assertEqual(workbook.sheetnames, ["Curation", "Summary"])
            finally:
                workbook.close()

    def test_run_writes_full_report_worksheets(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            input_path = temporary / "input.csv"
            output_path = temporary / "full_report.xlsx"
            input_path.write_text("ID,SMILES\nCMP001,CCO\n", encoding="utf-8")

            tables = curation.run(input_path, output_path, full_report=True)

            expected_sheets = [
                "Curated_records",
                "Summary",
                "Relation_groups",
                "Manual_review",
                "Audit_trail",
                "Metadata",
            ]
            self.assertEqual(list(tables), expected_sheets)
            workbook = load_workbook(output_path, read_only=True)
            try:
                self.assertEqual(workbook.sheetnames, expected_sheets)
            finally:
                workbook.close()

    def test_run_refuses_to_overwrite_existing_output(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            input_path = temporary / "input.csv"
            output_path = temporary / "output.xlsx"
            input_path.write_text("ID,SMILES\nCMP001,CCO\n", encoding="utf-8")
            output_path.write_bytes(b"keep this file")

            with self.assertRaises(FileExistsError):
                curation.run(input_path, output_path)
            self.assertEqual(output_path.read_bytes(), b"keep this file")


if __name__ == "__main__":
    unittest.main()
