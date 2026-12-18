import tempfile
import unittest
from pathlib import Path

from molsolvkit import mopac
from molsolvkit.runner import ParseError

MOPAC_STANDARD = """\
 *******************************************************************************
 ** Cite this work as: MOPAC2016, Version: 16.291W
 *******************************************************************************
          FINAL HEAT OF FORMATION =        -54.30630 KCAL/MOL =     -227.22 KJ/MOL
          TOTAL ENERGY            =       -458.38600 EV
          ELECTRONIC ENERGY       =      -1000.00000 EV  POINT GROUP:       C1
          CORE-CORE REPULSION     =        541.61400 EV
          GRADIENT NORM           =          0.01000
          DIPOLE                  =          0.20687 DEBYE    POINT GROUP:       C1
          NO. OF FILLED LEVELS    =          4
          IONIZATION POTENTIAL    =         10.352991 EV
          HOMO LUMO ENERGIES (EV) =        -10.353 0.402
          MOLECULAR WEIGHT        =         18.015

                             CARTESIAN COORDINATES

   1   O          0.000000000     0.000000000     0.000000000
   2   H          0.757000000     0.586000000     0.000000000
   3   H         -0.757000000     0.586000000     0.000000000

 == MOPAC DONE ==
"""

MOPAC_OLD_STYLE = """\
                   MOPAC2012 (Version: 14.014L)
          FINAL HEAT OF FORMATION =        208.04718 KCAL/MOL =     870.46940 KJ/MOL
          TOTAL ENERGY            =      -5263.90216 EV
          GRADIENT NORM           =          0.23148
          IONIZATION POTENTIAL    =         17.665261 EV
          NO. OF FILLED LEVELS    =          3

                  EIGENVALUES  
 -12.00000 -11.00000  -9.50000  -1.25000  -0.50000
  -0.10000

 DIPOLE           X         Y         Z       TOTAL
 POINT-CHG.    -1.032    10.672     3.850    11.392
 HYBRID         0.150    -0.425     0.620     0.766
 SUM           -0.882    10.247     4.470    11.214
"""

MOPAC_UHF = """\
          FINAL HEAT OF FORMATION =        -12.50000 KCAL/MOL =     -52.30 KJ/MOL
          TOTAL ENERGY            =       -150.00000 EV
          DIPOLE                  =          0.50000 DEBYE    POINT GROUP:       C1
          NO. OF ALPHA ELECTRONS  =          5
          NO. OF BETA  ELECTRONS  =          4
          IONIZATION POTENTIAL    =          8.500000 EV
          ALPHA SOMO LUMO (EV)    =         -8.500 -0.500
          BETA  SOMO LUMO (EV)    =         -7.900 -0.200
"""


class TestMopacInput(unittest.TestCase):
    def test_input_writer_opt(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "job.mop"
            mopac.write_mopac_input(
                p,
                ["C", "H"],
                [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)],
                method="pm7",
                charge=0,
                multiplicity=1,
                eps=78.4,
                task="opt",
                threads=1,
                extra_keywords="EF GNORM=1.0",
                title="ethanol",
            )
            lines = p.read_text(encoding="utf-8").splitlines()
            self.assertEqual(lines[0], "PM7 EPS=78.4 XYZ CHARGE=0 MS=0 THREADS=1 EF GNORM=1.0")
            self.assertEqual(lines[1], "ethanol")
            self.assertEqual(lines[2], "")
            self.assertEqual(lines[3].split()[0], "C")
            self.assertEqual(len(lines), 5)
            self.assertNotIn("1SCF", lines[0])
            self.assertNotIn("UHF", lines[0])

    def test_input_writer_open_shell_and_sp(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "job.mop"
            mopac.write_mopac_input(
                p,
                ["C", "H"],
                [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)],
                method="PM7",
                charge=0,
                multiplicity=2,
                eps=9.86,
                task="opt",
                threads=2,
                extra_keywords="EF GNORM=1.0 PULAY",
            )
            first = p.read_text(encoding="utf-8").splitlines()[0]
            self.assertEqual(
                first, "PM7 EPS=9.86 XYZ CHARGE=0 MS=0.5 THREADS=2 UHF EF GNORM=1.0 PULAY"
            )

            mopac.write_mopac_input(
                p,
                ["O", "O"],
                [(0, 0, 0), (1.2, 0, 0)],
                method="AM1",
                charge=-1,
                multiplicity=3,
                eps=78.4,
                task="sp",
                threads=1,
                extra_keywords="",
            )
            first = p.read_text(encoding="utf-8").splitlines()[0]
            self.assertEqual(first, "AM1 EPS=78.4 XYZ CHARGE=-1 MS=1 THREADS=1 UHF 1SCF")


class TestMopacParser(unittest.TestCase):
    def test_standard_output(self):
        v = mopac.parse_mopac_output(MOPAC_STANDARD)
        self.assertAlmostEqual(v["homo_eV"], -10.353)
        self.assertAlmostEqual(v["lumo_eV"], 0.402)
        self.assertAlmostEqual(v["heat_of_formation_kcal_mol"], -54.3063)
        self.assertAlmostEqual(v["total_energy_eV"], -458.386)
        self.assertAlmostEqual(v["dipole_D"], 0.20687)

    def test_old_style_eigenvalue_and_dipole_table_fallback(self):
        v = mopac.parse_mopac_output(MOPAC_OLD_STYLE)
        self.assertAlmostEqual(v["homo_eV"], -9.5)
        self.assertAlmostEqual(v["lumo_eV"], -1.25)
        self.assertAlmostEqual(v["dipole_D"], 11.214)
        self.assertAlmostEqual(v["heat_of_formation_kcal_mol"], 208.04718)

    def test_uhf_alpha_beta_somo_lumo_lines(self):
        v = mopac.parse_mopac_output(MOPAC_UHF)
        self.assertAlmostEqual(v["homo_eV"], -8.5)
        self.assertAlmostEqual(v["lumo_eV"], -0.5)
        self.assertAlmostEqual(v["homo_beta_eV"], -7.9)
        self.assertAlmostEqual(v["lumo_beta_eV"], -0.2)
        self.assertAlmostEqual(v["dipole_D"], 0.5)
        self.assertAlmostEqual(v["heat_of_formation_kcal_mol"], -12.5)

    def test_missing_results_raise(self):
        with self.assertRaises(ParseError):
            mopac.parse_mopac_output("nothing useful here")

    def test_geometry_from_standard_output(self):
        g = mopac.parse_mopac_geometry(MOPAC_STANDARD)
        self.assertIsNotNone(g)
        self.assertEqual(g["symbols"], ["O", "H", "H"])
        self.assertAlmostEqual(g["coords"][1][0], 0.757)
        self.assertAlmostEqual(g["coords"][2][0], -0.757)
        self.assertIsNone(mopac.parse_mopac_geometry(MOPAC_STANDARD, expected_symbols=["O", "H"]))
        self.assertIsNone(mopac.parse_mopac_geometry("no coordinates"))

    def test_geometry_from_arc_final_geometry_block(self):
        text = """\
          FINAL GEOMETRY OBTAINED                                    CHARGE
PM7 EPS=78.4 XYZ CHARGE=0
 ethanol

  C     0.10000000 +1   0.20000000 +1   0.30000000 +1      -0.1234
  H    -0.40000000 +1   0.50000000 +1   0.60000000 +1       0.1234
  O     1.00000000 +1   2.00000000 +1   3.00000000 +1       0.0000
 
"""
        g = mopac.parse_mopac_geometry(text, expected_symbols=["C", "H", "O"])
        self.assertIsNotNone(g)
        self.assertEqual(g["symbols"], ["C", "H", "O"])
        self.assertEqual(g["coords"][0], [0.1, 0.2, 0.3])
        self.assertEqual(g["coords"][1], [-0.4, 0.5, 0.6])
        self.assertEqual(g["coords"][2], [1.0, 2.0, 3.0])

    def test_geometry_block_with_blank_lines_between_atoms(self):
        # Real MOPAC output separates atom rows by blank lines.
        text = """\
          CARTESIAN COORDINATES
   ATOM   CHEMICAL          X               Y               Z
  NUMBER   SYMBOL      (ANGSTROMS)     (ANGSTROMS)     (ANGSTROMS)

     1      Tb         -0.12693099  *  -0.18679483  *   0.01504108  *

     2       O          2.26355120  *  -0.35115537  *  -0.11266648  *

          Empirical Formula: Tb O
"""
        g = mopac.parse_mopac_geometry(text, expected_symbols=["Tb", "O"])
        self.assertIsNotNone(g)
        self.assertEqual(g["symbols"], ["Tb", "O"])
        self.assertAlmostEqual(g["coords"][0][0], -0.12693099)
        self.assertAlmostEqual(g["coords"][1][2], -0.11266648)

    def test_geometry_uses_last_valid_block(self):
        text = """\
     CARTESIAN COORDINATES
     1 O 0.0 0.0 0.0
     2 H 1.0 0.0 0.0

     CARTESIAN COORDINATES
     1 O 0.5 0.5 0.5
"""
        # Last block has the wrong atom count -> fall back to the earlier block.
        g = mopac.parse_mopac_geometry(text, expected_symbols=["O", "H"])
        self.assertIsNotNone(g)
        self.assertEqual(g["coords"][0], [0.0, 0.0, 0.0])
        self.assertEqual(g["coords"][1], [1.0, 0.0, 0.0])


if __name__ == "__main__":
    unittest.main()
