import math
import unittest

from molsolvkit.qm_descriptors import (
    QM_VALUE_KEYS,
    assemble_solvent_values,
    frontier_descriptors_ha,
    round_descriptor_value,
)


class TestFrontierDescriptorsHartree(unittest.TestCase):
    def test_known_values_default_softness(self):
        d = frontier_descriptors_ha(-0.30, 0.05)
        self.assertAlmostEqual(d["Gap_Ha"], 0.35)
        self.assertAlmostEqual(d["Hardness_Ha"], 0.175)
        self.assertAlmostEqual(d["Softness_Ha_inv"], 1.0 / 0.35)  # 1 / (2 * eta)
        self.assertAlmostEqual(d["Electronegativity_Ha"], 0.125)  # -(H + L) / 2
        self.assertAlmostEqual(d["IP_Ha"], 0.30)
        self.assertAlmostEqual(d["EA_Ha"], -0.05)
        self.assertAlmostEqual(d["Electrophilicity_Ha"], 0.015625 / 0.35)  # mu^2 / gap
        self.assertAlmostEqual(d["HOMO_Ha"], -0.30)
        self.assertAlmostEqual(d["LUMO_Ha"], 0.05)

    def test_legacy_softness(self):
        d = frontier_descriptors_ha(-0.30, 0.05, legacy_softness=True)
        self.assertAlmostEqual(d["Softness_Ha_inv"], 2.0 / 0.35)  # 1 / eta

    def test_zero_gap_is_safe(self):
        d = frontier_descriptors_ha(-0.2, -0.2)
        self.assertEqual(d["Gap_Ha"], 0.0)
        self.assertIsNone(d["Softness_Ha_inv"])
        self.assertIsNone(d["Electrophilicity_Ha"])

    def test_negative_gap_is_safe(self):
        d = frontier_descriptors_ha(-0.1, -0.2)
        self.assertAlmostEqual(d["Gap_Ha"], -0.1)
        self.assertIsNone(d["Softness_Ha_inv"])
        self.assertIsNone(d["Electrophilicity_Ha"])


class TestAssembleSolventValues(unittest.TestCase):
    def test_key_order_and_values(self):
        parsed = {
            "E_Ha": -100.123456789,
            "HOMO_Ha": -0.30,
            "LUMO_Ha": 0.05,
            "Dipole_au": 0.923,
            "SMD_CDS_kcal_mol": 3.85941,
            "VirialRatio": 2.004042,
        }
        vals = assemble_solvent_values(parsed)
        self.assertEqual(list(vals.keys()), QM_VALUE_KEYS)
        self.assertEqual(len(vals), 13)
        self.assertAlmostEqual(vals["E_Ha"], -100.123456789)
        self.assertAlmostEqual(vals["Dipole_au"], 0.923)
        self.assertAlmostEqual(vals["SMD_CDS_kcal_mol"], 3.85941)
        self.assertAlmostEqual(vals["VirialRatio"], 2.004042)
        self.assertAlmostEqual(vals["Softness_Ha_inv"], 1.0 / 0.35)

        legacy = assemble_solvent_values(parsed, legacy_softness=True)
        self.assertAlmostEqual(legacy["Softness_Ha_inv"], 2.0 / 0.35)

    def test_optional_dipole_and_virial(self):
        parsed = {
            "E_Ha": -10.0,
            "HOMO_Ha": -0.3,
            "LUMO_Ha": 0.05,
            "Dipole_au": None,
            "SMD_CDS_kcal_mol": 1.5,
            "VirialRatio": None,
        }
        vals = assemble_solvent_values(parsed)
        self.assertIsNone(vals["Dipole_au"])
        self.assertIsNone(vals["VirialRatio"])
        self.assertAlmostEqual(vals["IP_Ha"], 0.3)


class TestRounding(unittest.TestCase):
    def test_round_descriptor_value(self):
        self.assertEqual(round_descriptor_value("HOMO_Ha", -0.123456789123), -0.12345679)
        self.assertEqual(round_descriptor_value("Delta_E_Ha", -0.376543211), -0.37654321)
        self.assertEqual(round_descriptor_value("Softness_Ha_inv", 2.857142857142), 2.85714286)
        self.assertEqual(round_descriptor_value("MPI_kcal_mol", 3.2226123), 3.222612)
        self.assertIsNone(round_descriptor_value("X", None))
        self.assertIsNone(round_descriptor_value("X", math.nan))
        self.assertIsNone(round_descriptor_value("X", math.inf))


if __name__ == "__main__":
    unittest.main()
