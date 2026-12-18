import unittest

from molsolvkit import surface
from molsolvkit.runner import ParseError

MWFN_SUMMARY = """\
 Sphericity:   0.7112

       ================= Summary of surface analysis =================
 
 Volume:  1409.39366 Bohr^3  ( 208.85059 Angstrom^3)
 Estimated density according to mass and volume (M/V):    1.0037 g/cm^3
 Minimal value:     -4.01244 kcal/mol   Maximal value:     11.25085 kcal/mol
 Overall surface area:         687.98152 Bohr^2  ( 192.65445 Angstrom^2)
 Positive surface area:        503.76255 Bohr^2  ( 141.06788 Angstrom^2)
 Negative surface area:        184.21897 Bohr^2  (  51.58657 Angstrom^2)
 Overall average value:    0.00361937 a.u. (      2.27119 kcal/mol)
 Positive average value:   0.00597824 a.u. (      3.75140 kcal/mol)
 Negative average value:  -0.00283118 a.u. (     -1.77659 kcal/mol)
 Overall variance (sigma^2_tot):  0.00001471 a.u.^2 (     5.79147 (kcal/mol)^2)
 Positive variance:        0.00001187 a.u.^2 (      4.67442 (kcal/mol)^2)
 Negative variance:        0.00000284 a.u.^2 (      1.11704 (kcal/mol)^2)
 Balance of charges (nu):   0.15567578
 Product of sigma^2_tot and nu:   0.00000229 a.u.^2 (    0.90159 (kcal/mol)^2)
 Internal charge separation (Pi):   0.00418574 a.u. (      2.62659 kcal/mol)
 Molecular polarity index (MPI):   0.13974566 eV (      3.22261 kcal/mol)
 Nonpolar surface area (|ESP| <= 10 kcal/mol):    191.70 Angstrom^2  ( 99.50 %)
 Polar surface area (|ESP| > 10 kcal/mol):          0.96 Angstrom^2  (  0.50 %)
 Overall skewness:        -0.1011547792
 Positive skewness:        0.3315160857
 Negative skewness:       -0.1469724555
 
 Surface analysis finished!
 Total wall clock time passed during this task:    27 s
                    ---------- Post-processing menu ----------
 -3 Visualize the surface
 -1 Return to upper level menu
 "q": Exit program gracefully
"""


class TestMultiwfnParser(unittest.TestCase):
    def test_real_style_summary(self):
        v = surface.parse_multiwfn_surface(MWFN_SUMMARY)
        self.assertEqual(len(v), 14)
        self.assertEqual(list(v.keys()), surface.SURFACE_VALUE_KEYS)
        self.assertAlmostEqual(v["MPI"], 3.22261)
        self.assertAlmostEqual(v["ESP_min"], -4.01244)
        self.assertAlmostEqual(v["ESP_max"], 11.25085)
        self.assertAlmostEqual(v["ESP_avg"], 2.27119)
        self.assertAlmostEqual(v["ESP_avg_neg"], -1.77659)
        self.assertAlmostEqual(v["sigma2_pos"], 4.67442)
        self.assertAlmostEqual(v["sigma2_neg"], 1.11704)
        self.assertAlmostEqual(v["nu"], 0.15567578)
        self.assertAlmostEqual(v["skew_overall"], -0.1011547792)
        self.assertAlmostEqual(v["SA_nonpolar"], 191.70)
        self.assertAlmostEqual(v["SA_polar"], 0.96)
        self.assertAlmostEqual(v["Sphericity"], 0.7112)
        self.assertAlmostEqual(v["Volume_Bohr3"], 1409.39366)
        self.assertAlmostEqual(v["Density"], 1.0037)

    def test_not_finished_raises(self):
        with self.assertRaises(ParseError):
            surface.parse_multiwfn_surface("no summary here")

    def test_missing_field_raises_with_name(self):
        text = "\n".join(ln for ln in MWFN_SUMMARY.splitlines() if "Molecular polarity index" not in ln)
        with self.assertRaises(ParseError) as ctx:
            surface.parse_multiwfn_surface(text)
        self.assertIn("MPI", str(ctx.exception))

        text2 = "\n".join(ln for ln in MWFN_SUMMARY.splitlines() if "Sphericity" not in ln)
        with self.assertRaises(ParseError) as ctx2:
            surface.parse_multiwfn_surface(text2)
        self.assertIn("Sphericity", str(ctx2.exception))

    def test_response_sequence_matches_reference_procedure(self):
        self.assertEqual(
            surface.MULTIWFN_SURFACE_RESPONSES,
            ["12", "1", "1", "0.001", "2", "1", "3", "0.20", "0", "-1", "-1", "q"],
        )
        self.assertTrue(surface.MULTIWFN_RESPONSE_TEXT.endswith("q\n"))


if __name__ == "__main__":
    unittest.main()
