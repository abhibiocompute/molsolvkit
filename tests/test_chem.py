import math
import unittest

from molsolvkit.chem import (
    MoleculeError,
    coordinates_hash,
    format_xyz,
    prepare_molecule,
    read_xyz,
)


class TestPrepareMolecule(unittest.TestCase):
    def test_ethanol(self):
        p = prepare_molecule("CCO")
        self.assertEqual(p["canonical_smiles"], "CCO")
        self.assertEqual(p["charge"], 0)
        self.assertEqual(p["multiplicity"], 1)
        self.assertEqual(p["electrons"], 26)  # 2*6 + 6*1 + 8
        self.assertEqual(len(p["symbols"]), 9)  # C2 H6 O
        self.assertEqual(len(p["coords"]), 9)
        self.assertEqual(p["force_field"], "MMFF94s")
        self.assertEqual(p["descriptors"]["formula"], "C2H6O")
        self.assertEqual(p["descriptors"]["heavy_atoms"], 3)
        self.assertEqual(p["descriptors"]["hbd"], 1)
        self.assertEqual(p["descriptors"]["hba"], 1)
        for x, y, z in p["coords"]:
            self.assertTrue(all(math.isfinite(v) for v in (x, y, z)))

    def test_ammonium_charge_and_electrons_from_bracket_hydrogens(self):
        p = prepare_molecule("[NH4+]")
        self.assertEqual(p["charge"], 1)
        self.assertEqual(p["multiplicity"], 1)
        self.assertEqual(p["electrons"], 10)  # 7 + 4 - 1
        self.assertEqual(len(p["symbols"]), 5)
        self.assertEqual(p["descriptors"]["formula"], "H4N+")

    def test_methyl_radical_is_doublet(self):
        p = prepare_molecule("[CH3]")
        self.assertEqual(p["charge"], 0)
        self.assertEqual(p["multiplicity"], 2)
        self.assertEqual(p["electrons"], 9)
        self.assertEqual(len(p["symbols"]), 4)  # C + 3 H
        self.assertEqual(p["descriptors"]["radical_electrons"], 1)

    def test_triplet_oxygen_with_explicit_multiplicity(self):
        p = prepare_molecule("[O][O]", multiplicity=3)
        self.assertEqual(p["multiplicity"], 3)
        self.assertEqual(p["electrons"], 16)
        self.assertEqual(len(p["symbols"]), 2)

    def test_explicit_charge_override(self):
        p = prepare_molecule("CCO", charge=1)
        self.assertEqual(p["charge"], 1)
        self.assertEqual(p["electrons"], 25)  # odd -> doublet by default
        self.assertEqual(p["multiplicity"], 2)

    def test_charge_multiplicity_mismatch(self):
        with self.assertRaises(MoleculeError):
            prepare_molecule("CCO", charge=0, multiplicity=2)
        with self.assertRaises(MoleculeError):
            prepare_molecule("CCO", charge=0, multiplicity=0)
        with self.assertRaises(MoleculeError):
            prepare_molecule("CCO", charge=0, multiplicity=4)

    def test_invalid_smiles(self):
        with self.assertRaises(MoleculeError):
            prepare_molecule("this_is_not_a_smiles")
        with self.assertRaises(MoleculeError):
            prepare_molecule("")
        with self.assertRaises(MoleculeError):
            prepare_molecule("CCO", charge="abc")

    def test_largest_fragment(self):
        p = prepare_molecule("CC(=O)[O-].[Na+]", largest_fragment=True)
        self.assertEqual(p["canonical_smiles"], "CC(=O)[O-]")
        self.assertEqual(p["descriptors"]["formula"], "C2H3O2-")
        self.assertNotIn("Na", p["symbols"])
        self.assertEqual(p["charge"], -1)
        self.assertEqual(p["electrons"], 32)
        self.assertEqual(p["multiplicity"], 1)

    def test_seed_is_deterministic(self):
        a = prepare_molecule("CCO", seed=42)
        b = prepare_molecule("CCO", seed=42)
        self.assertEqual(
            coordinates_hash(a["symbols"], a["coords"]),
            coordinates_hash(b["symbols"], b["coords"]),
        )

    def test_xyz_round_trip(self):
        p = prepare_molecule("CCO")
        text = format_xyz(p["symbols"], p["coords"], comment="ethanol")
        lines = text.splitlines()
        self.assertEqual(lines[0], "9")
        self.assertEqual(lines[1], "ethanol")
        syms, xyz = read_xyz(text)
        self.assertEqual(syms, p["symbols"])
        for a, b in zip(xyz, p["coords"]):
            for u, v in zip(a, b):
                self.assertAlmostEqual(u, v, places=6)


if __name__ == "__main__":
    unittest.main()
