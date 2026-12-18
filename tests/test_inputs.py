import tempfile
import unittest
from pathlib import Path

from molsolvkit.inputs import InputError, load_molecules


class TestLoadMolecules(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def test_csv_autodetect(self):
        p = self.tmp / "mols.csv"
        p.write_text(
            "Name,SMILES,charge,multiplicity\n"
            "ethanol,CCO,,\n"
            "ammonium,[NH4+],,\n"
            "custom,CCO,1,2\n",
            encoding="utf-8",
        )
        rows = load_molecules(input_path=str(p))
        self.assertEqual(len(rows), 3)
        self.assertEqual([r["id"] for r in rows], ["ethanol", "ammonium", "custom"])
        self.assertEqual([r["smiles"] for r in rows], ["CCO", "[NH4+]", "CCO"])
        self.assertIsNone(rows[0]["charge"])
        self.assertIsNone(rows[0]["multiplicity"])
        self.assertEqual(int(rows[2]["charge"]), 1)
        self.assertEqual(int(rows[2]["multiplicity"]), 2)

    def test_explicit_columns_and_missing_smiles_column(self):
        p = self.tmp / "mols.csv"
        p.write_text("compound,smiles_text\naspirin,CC(=O)Oc1ccccc1C(=O)O\n", encoding="utf-8")
        rows = load_molecules(input_path=str(p), smiles_col="smiles_text", id_col="compound")
        self.assertEqual(
            rows,
            [{"id": "aspirin", "smiles": "CC(=O)Oc1ccccc1C(=O)O", "charge": None, "multiplicity": None}],
        )
        with self.assertRaises(InputError):
            load_molecules(input_path=str(p))
        with self.assertRaises(InputError):
            load_molecules(input_path=str(p), smiles_col="nope")
        with self.assertRaises(InputError):
            load_molecules(input_path=str(p), id_col="nope")

    def test_tsv_and_auto_ids(self):
        p = self.tmp / "mols.tsv"
        p.write_text("SMILES\tcharge\nCCO\t0\nc1ccccc1\t0\n", encoding="utf-8")
        rows = load_molecules(input_path=str(p))
        self.assertEqual([r["id"] for r in rows], ["mol_0001", "mol_0002"])
        self.assertEqual([r["smiles"] for r in rows], ["CCO", "c1ccccc1"])

    def test_txt_sniffed_delimiter(self):
        p = self.tmp / "mols.txt"
        p.write_text("id;SMILES\nx;CCO\n", encoding="utf-8")
        rows = load_molecules(input_path=str(p))
        self.assertEqual(rows[0]["id"], "x")
        self.assertEqual(rows[0]["smiles"], "CCO")

    def test_smi(self):
        p = self.tmp / "mols.smi"
        p.write_text("# comment\nCCO ethanol\nc1ccccc1\n\n[NH4+] ammonium\n", encoding="utf-8")
        rows = load_molecules(input_path=str(p))
        self.assertEqual([r["id"] for r in rows], ["ethanol", "mol_0002", "ammonium"])
        self.assertEqual([r["smiles"] for r in rows], ["CCO", "c1ccccc1", "[NH4+]"])

    def test_xlsx(self):
        import pandas as pd

        p = self.tmp / "mols.xlsx"
        df = pd.DataFrame({"ID": ["water", "methane"], "SMILES": ["O", "C"]})
        df.to_excel(p, index=False)
        rows = load_molecules(input_path=str(p))
        self.assertEqual([r["id"] for r in rows], ["water", "methane"])
        self.assertEqual([r["smiles"] for r in rows], ["O", "C"])

    def test_smiles_list(self):
        rows = load_molecules(smiles_list=["CCO", " c1ccccc1 "])
        self.assertEqual([r["id"] for r in rows], ["mol_0001", "mol_0002"])
        self.assertEqual(rows[1]["smiles"], "c1ccccc1")

    def test_missing_input(self):
        with self.assertRaises(InputError):
            load_molecules(input_path=str(self.tmp / "missing.csv"))
        with self.assertRaises(InputError):
            load_molecules()

    def test_empty_file(self):
        p = self.tmp / "empty.csv"
        p.write_text("SMILES\n", encoding="utf-8")
        with self.assertRaises(InputError):
            load_molecules(input_path=str(p))


if __name__ == "__main__":
    unittest.main()
