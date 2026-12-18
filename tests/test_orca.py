import tempfile
import unittest
from pathlib import Path

from molsolvkit import orca
from molsolvkit.runner import ParseError

ORCA_SMD_CLOSED = """\
                                 *****************
                                 * O   R   C   A *
                                 *****************
    ORCA fake SMD single point

SMD CDS free energy correction energy :                 3.85941     Kcal/mol
Total energy after final integration           :  -1687.390106152 Eh
Total Energy after SMD CDS correction =             -1687.383955785 Eh

----------------
TOTAL SCF ENERGY
----------------

Total Energy       :      -1687.38395578472227 Eh          -45916.05176 eV

Virial Ratio       :        2.00404272162978

----------------
ORBITAL ENERGIES
----------------
NO   OCC          E(Eh)            E(eV)
 0   2.0000     -20.000000      -544.2280
 1   2.0000     -20.000000      -544.2280
 2   2.0000      -0.300000        -8.1634
 3   0.0000       0.050000         1.3606
 4   0.0000       0.100000         2.7211

------------------
MOLECULAR ORBITALS
------------------
  0   2.0000   -0.123456  0.234567
  1   2.0000    0.345678  0.456789

----------------
DIPOLE MOMENT
----------------
Magnitude (a.u.)   :      0.923000
Magnitude (Debye)  :      2.34567

****ORCA TERMINATED NORMALLY****
"""

ORCA_SMD_OPEN = """\
SMD CDS free energy correction energy :                 6.20062     Kcal/mol
----------------
TOTAL SCF ENERGY
----------------
Total Energy       :      -100.50000000000000 Eh
Virial Ratio       :        2.003930
----------------
ORBITAL ENERGIES
----------------
SPIN UP ORBITALS
NO   OCC          E(Eh)            E(eV)
 0   1.0000     -19.000000     -517.0163
 1   1.0000      -0.500000      -13.6057
 2   0.0000       0.100000        2.7211
SPIN DOWN ORBITALS
NO   OCC          E(Eh)            E(eV)
 0   1.0000     -18.500000     -503.4106
 1   1.0000      -0.400000      -10.8846
 2   0.0000       0.200000        5.4423
----------------
DIPOLE MOMENT
----------------
Magnitude (a.u.)   :      1.100000
****ORCA TERMINATED NORMALLY****
"""

ORCA_SMD_IRREP = """\
SMD CDS free energy correction energy :   1.50000 Kcal/mol
TOTAL SCF ENERGY
----------------
Total Energy       :   -50.00000000000000 Eh
Virial Ratio       :   2.000000
ORBITAL ENERGIES
----------------
NO   OCC          E(Eh)            E(eV)    Irrep
 0   2.0000      -0.300000        -8.1634    0-A1
 1   2.0000      -0.200000        -5.4423    1-A1
 2   0.0000       0.050000         1.3606    2-A1
----------------
"""


class TestOrcaInput(unittest.TestCase):
    def test_default_smd_input(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "job.inp"
            orca.write_orca_input(
                p,
                ["O", "H", "H"],
                [(0.0, 0.0, 0.0), (0.96, 0.0, 0.0), (-0.24, 0.93, 0.0)],
                charge=0,
                multiplicity=1,
                method="b3lyp",
                basis="def2-TZVP",
                smd_solvent="WATER",
                threads=1,
                memory_mb_per_core=1500,
            )
            lines = p.read_text(encoding="utf-8").splitlines()
            self.assertEqual(lines[0], "! B3LYP def2-TZVP TightSCF")
            self.assertNotIn("%pal", "\n".join(lines))
            self.assertIn("%maxcore 1500", lines)
            idx = lines.index("%cpcm")
            self.assertEqual(lines[idx + 1].strip(), "smd true")
            self.assertEqual(lines[idx + 2].strip(), 'SMDSOLVENT "WATER"')
            self.assertEqual(lines[idx + 3].strip(), "end")
            self.assertIn("* xyz 0 1", lines)
            self.assertEqual(sum(1 for ln in lines if ln.startswith("* xyz")), 1)
            self.assertEqual(lines[-1], "*")

    def test_extra_keywords_pal_basis_spaces_and_custom_smd(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "job.inp"
            orca.write_orca_input(
                p,
                ["O", "O"],
                [(0.0, 0.0, 0.0), (1.2, 0.0, 0.0)],
                charge=0,
                multiplicity=3,
                method="pbe0-d3bj",
                basis="def2-TZVP RIJCOSX def2/J",
                smd_solvent="1-OCTANOL",
                threads=4,
                memory_mb_per_core=1000,
                extra="CHELPG",
            )
            lines = p.read_text(encoding="utf-8").splitlines()
            self.assertEqual(
                lines[0], "! PBE0 D3BJ def2-TZVP RIJCOSX def2/J TightSCF CHELPG"
            )
            self.assertIn("%pal nprocs 4 end", lines)
            self.assertIn("%maxcore 1000", lines)
            self.assertIn('  SMDSOLVENT "1-OCTANOL"', lines)
            self.assertIn("* xyz 0 3", lines)

            # Multi-line extra block is inserted verbatim before the coordinates.
            orca.write_orca_input(
                p,
                ["C", "H"],
                [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)],
                charge=-1,
                multiplicity=2,
                method="B3LYP D3BJ",
                basis="def2-SVP",
                smd_solvent="n-hexane",
                threads=1,
                memory_mb_per_core=1000,
                extra="%scf\nMaxIter 300\nend",
            )
            text = p.read_text(encoding="utf-8")
            self.assertIn("%scf\nMaxIter 300\nend", text)
            self.assertLess(text.index("%scf"), text.index("* xyz -1 2"))
            self.assertIn('  SMDSOLVENT "n-hexane"', text)

    def test_method_normalization(self):
        self.assertEqual(orca.normalize_orca_method("b3lyp"), "B3LYP")
        self.assertEqual(orca.normalize_orca_method("b3lyp-d3bj"), "B3LYP D3BJ")
        self.assertEqual(orca.normalize_orca_method("B3LYP D3BJ"), "B3LYP D3BJ")
        self.assertEqual(orca.normalize_orca_method("b3lyp-d3"), "B3LYP D3")
        self.assertEqual(orca.normalize_orca_method("wb97x-d3"), "wB97X-D3")
        self.assertEqual(orca.normalize_orca_method("m06-2x"), "M062X")
        self.assertEqual(orca.normalize_orca_method("pbe0-d3bj"), "PBE0 D3BJ")
        self.assertEqual(orca.normalize_orca_method("cam-b3lyp"), "CAM-B3LYP")
        self.assertEqual(orca.normalize_orca_method("B3LYP D3BJ RIJCOSX"), "B3LYP D3BJ RIJCOSX")
        with self.assertRaises(ValueError):
            orca.normalize_orca_method("")


class TestOrcaParser(unittest.TestCase):
    def test_closed_shell_smd_output(self):
        v = orca.parse_orca_smd_output(ORCA_SMD_CLOSED)
        self.assertAlmostEqual(v["E_Ha"], -1687.38395578472227)
        self.assertAlmostEqual(v["HOMO_Ha"], -0.30)
        self.assertAlmostEqual(v["LUMO_Ha"], 0.05)
        self.assertAlmostEqual(v["Dipole_au"], 0.923)
        self.assertAlmostEqual(v["SMD_CDS_kcal_mol"], 3.85941)
        self.assertAlmostEqual(v["VirialRatio"], 2.00404272162978)

    def test_open_shell_uses_alpha_orbitals(self):
        v = orca.parse_orca_smd_output(ORCA_SMD_OPEN)
        self.assertAlmostEqual(v["E_Ha"], -100.5)
        self.assertAlmostEqual(v["HOMO_Ha"], -0.5)
        self.assertAlmostEqual(v["LUMO_Ha"], 0.1)
        self.assertAlmostEqual(v["Dipole_au"], 1.1)
        self.assertAlmostEqual(v["SMD_CDS_kcal_mol"], 6.20062)
        self.assertAlmostEqual(v["VirialRatio"], 2.00393)

    def test_extra_irrep_column_and_optional_fields(self):
        v = orca.parse_orca_smd_output(ORCA_SMD_IRREP)
        self.assertAlmostEqual(v["E_Ha"], -50.0)
        self.assertAlmostEqual(v["HOMO_Ha"], -0.2)
        self.assertAlmostEqual(v["LUMO_Ha"], 0.05)
        self.assertAlmostEqual(v["SMD_CDS_kcal_mol"], 1.5)
        self.assertIsNone(v["Dipole_au"])
        self.assertAlmostEqual(v["VirialRatio"], 2.0)

    def test_fallback_to_final_single_point_energy(self):
        text = """\
SMD CDS free energy correction energy : 3.85941 Kcal/mol
FINAL SINGLE POINT ENERGY      -100.123456789012
Virial Ratio       :   2.000000
ORBITAL ENERGIES
----------------
 0   2.0000      -0.300000   -8.1634
 1   0.0000       0.050000    1.3606
"""
        v = orca.parse_orca_smd_output(text)
        self.assertAlmostEqual(v["E_Ha"], -100.123456789012)
        self.assertAlmostEqual(v["HOMO_Ha"], -0.3)
        self.assertAlmostEqual(v["LUMO_Ha"], 0.05)

    def test_missing_parts_raise(self):
        with self.assertRaises(ParseError):
            orca.parse_orca_smd_output("no output")
        # missing CDS correction (not an SMD job)
        no_cds = ORCA_SMD_CLOSED.replace("SMD CDS free energy correction energy :                 3.85941     Kcal/mol\n", "")
        with self.assertRaises(ParseError) as ctx:
            orca.parse_orca_smd_output(no_cds)
        self.assertIn("SMD CDS", str(ctx.exception))
        # missing orbitals
        no_orb = ORCA_SMD_CLOSED.split("----------------\nORBITAL ENERGIES")[0]
        with self.assertRaises(ParseError):
            orca.parse_orca_smd_output(no_orb)
        # missing energy
        no_energy = """\
SMD CDS free energy correction energy : 3.85941 Kcal/mol
ORBITAL ENERGIES
----------------
 0   2.0000      -0.300000   -8.1634
 1   0.0000       0.050000    1.3606
"""
        with self.assertRaises(ParseError):
            orca.parse_orca_smd_output(no_energy)


if __name__ == "__main__":
    unittest.main()
