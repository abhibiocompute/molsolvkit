import contextlib
import io
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pandas as pd

from molsolvkit import cli
from molsolvkit.chem import read_xyz
from molsolvkit.qm_descriptors import (
    QM_COLUMN_TEMPLATES,
    QM_VALUE_KEYS,
    SURFACE_COLUMN_TEMPLATES,
    SURFACE_VALUE_KEYS,
    assemble_solvent_values,
    round_descriptor_value,
)

FAKE_SCRIPT = Path(__file__).with_name("fake_engines.py").resolve()

META_COLUMNS = [
    "id",
    "smiles",
    "smiles_canonical",
    "charge",
    "multiplicity",
    "polar_solvent",
    "polar_eps",
    "polar_smd_solvent",
    "nonpolar_solvent",
    "nonpolar_eps",
    "nonpolar_smd_solvent",
    "mopac_method",
    "qm_method",
    "qm_basis",
    "status",
    "error",
    "polar_status",
    "polar_error",
    "nonpolar_status",
    "nonpolar_error",
]


def _py_launcher(kind: str) -> str:
    # A .py executable is run with the current Python interpreter by
    # molsolvkit.runner.exe_command, which keeps stdin forwarding intact on Windows
    # (batch .cmd wrappers consume redirected stdin).
    return (
        "import runpy, sys\n"
        f"sys.argv = [{str(FAKE_SCRIPT)!r}, {kind!r}] + sys.argv[1:]\n"
        f"runpy.run_path({str(FAKE_SCRIPT)!r}, run_name='__main__')\n"
    )


def make_engine_dir(directory: Path) -> Path:
    """Create fake mopac / orca / orca_2mkl / Multiwfn_noGUI wrappers."""
    directory.mkdir(parents=True, exist_ok=True)
    wrappers = [
        ("mopac", "mopac"),
        ("orca", "orca"),
        ("orca_2mkl", "orca_2mkl"),
        ("Multiwfn_noGUI", "multiwfn"),
    ]
    for name, kind in wrappers:
        if os.name == "nt":
            if kind == "multiwfn":
                # Needs stdin forwarding: use a .py executable (see _py_launcher).
                wrapper = directory / f"{name}.py"
                wrapper.write_text(_py_launcher(kind), encoding="utf-8")
            else:
                wrapper = directory / f"{name}.cmd"
                wrapper.write_text(
                    f'@echo off\n"{sys.executable}" "{FAKE_SCRIPT}" {kind} %*\n',
                    encoding="ascii",
                )
        else:
            wrapper = directory / name
            wrapper.write_text(
                f'#!/bin/sh\nexec "{sys.executable}" "{FAKE_SCRIPT}" {kind} "$@"\n',
                encoding="utf-8",
            )
            wrapper.chmod(0o755)
    return directory


def orca_input_coords(text: str):
    lines = text.splitlines()
    start = next(i for i, ln in enumerate(lines) if ln.startswith("* xyz")) + 1
    coords = []
    for ln in lines[start:]:
        if ln.strip() == "*":
            break
        parts = ln.split()
        coords.append((float(parts[1]), float(parts[2]), float(parts[3])))
    return coords


def expected_descriptor_columns(polar="Water", nonpolar="Octanol", surface=True):
    cols = []
    for suffix in (polar, nonpolar):
        cols += [QM_COLUMN_TEMPLATES[k].format(s=suffix) for k in QM_VALUE_KEYS]
    cols.append(f"Delta_E_{nonpolar}_minus_{polar}_Ha")
    if surface:
        for suffix in (polar, nonpolar):
            cols += [SURFACE_COLUMN_TEMPLATES[k].format(s=suffix) for k in SURFACE_VALUE_KEYS]
    return cols


WATER_RAW = {
    "E_Ha": -100.123456789,
    "HOMO_Ha": -0.30,
    "LUMO_Ha": 0.05,
    "Dipole_au": 0.923,
    "SMD_CDS_kcal_mol": 3.85941,
    "VirialRatio": 2.004042,
}
NONPOLAR_RAW = {
    "E_Ha": -100.5,
    "HOMO_Ha": -0.25,
    "LUMO_Ha": 0.025,
    "Dipole_au": 1.1,
    "SMD_CDS_kcal_mol": 6.20062,
    "VirialRatio": 2.00393,
}

WATER_SURFACE = {
    "MPI": 3.22261,
    "ESP_min": -4.01244,
    "ESP_max": 11.25085,
    "ESP_avg": 2.27119,
    "ESP_avg_neg": -1.77659,
    "sigma2_pos": 4.67442,
    "sigma2_neg": 1.11704,
    "nu": 0.15567578,
    "skew_overall": -0.1011547792,
    "SA_nonpolar": 191.70,
    "SA_polar": 0.96,
    "Sphericity": 0.7112,
    "Volume_Bohr3": 1409.39366,
    "Density": 1.0037,
}
NONPOLAR_SURFACE = {
    "MPI": 5.5,
    "ESP_min": -20.5,
    "ESP_max": 30.25,
    "ESP_avg": 1.5,
    "ESP_avg_neg": -5.25,
    "sigma2_pos": 12.3456,
    "sigma2_neg": 23.4567,
    "nu": 0.3,
    "skew_overall": 0.2,
    "SA_nonpolar": 200.0,
    "SA_polar": 50.0,
    "Sphericity": 0.8,
    "Volume_Bohr3": 1500.12345,
    "Density": 1.1,
}


class PipelineTestBase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.eng = make_engine_dir(self.tmp / "engines")
        self.log_dir = self.tmp / "logs"
        self.log_dir.mkdir()

    def tearDown(self):
        self._tmp.cleanup()

    def _run(self, argv, env_extra=None):
        out_buf, err_buf = io.StringIO(), io.StringIO()
        env_patch = {
            "FAKE_ENGINE_LOG_DIR": str(self.log_dir),
            "FAKE_MOPAC_FAIL_CHARGES": "",
            "FAKE_ORCA_FAIL_CHARGES": "",
            "FAKE_ORCA_FAIL_SOLVENTS": "",
            "FAKE_ORCA_BAD_OUTPUT_SOLVENTS": "",
            "FAKE_ORCA_2MKL_FAIL": "",
            "FAKE_MULTIWFN_FAIL_SOLVENTS": "",
            "FAKE_MULTIWFN_MISSING_FIELD": "",
        }
        if env_extra:
            env_patch.update(env_extra)
        with mock.patch.dict(os.environ, env_patch, clear=False):
            with contextlib.redirect_stdout(out_buf), contextlib.redirect_stderr(err_buf):
                try:
                    rc = cli.main(argv)
                except SystemExit as exc:  # argparse errors / --help
                    rc = int(exc.code) if isinstance(exc.code, int) else 1
        return rc, out_buf.getvalue(), err_buf.getvalue()

    def _log_lines(self):
        lines = []
        for path in sorted(self.log_dir.glob("*.log")):
            lines.extend(ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip())
        return lines

    def _count(self, engine):
        return sum(1 for ln in self._log_lines() if ln.startswith(engine + " "))

    def _base_argv(self, csv_path, out_path, work_dir, extra=None):
        argv = [
            "--input", str(csv_path),
            "-o", str(out_path),
            "--work-dir", str(work_dir),
            "--mopac-path", str(self.eng),
            "--orca-path", str(self.eng),
            "--multiwfn-path", str(self.eng),
            "--qm-threads", "2",
            "--qm-memory-mb", "4000",
            "--multiwfn-threads", "2",
            "--seed", "42",
        ]
        if extra:
            argv += list(extra)
        return argv

    @staticmethod
    def _row(df, mol_id):
        rows = df[df["id"] == mol_id]
        assert len(rows) == 1, f"expected exactly one row for {mol_id!r}"
        return rows.iloc[0]

    def _assert_solvent_qm(self, row, suffix, raw, expected_softness=None):
        vals = assemble_solvent_values(raw, legacy_softness=expected_softness == "legacy")
        for key in QM_VALUE_KEYS:
            col = QM_COLUMN_TEMPLATES[key].format(s=suffix)
            self.assertAlmostEqual(
                row[col],
                round_descriptor_value(key, vals[key]),
                places=8 if key.endswith("_Ha") else 6,
                msg=col,
            )

    def _assert_surface(self, row, suffix, surf):
        for key in SURFACE_VALUE_KEYS:
            col = SURFACE_COLUMN_TEMPLATES[key].format(s=suffix)
            self.assertAlmostEqual(row[col], round(surf[key], 6), places=6, msg=col)


class TestDefaultTwoSolventPipeline(PipelineTestBase):
    def test_full_pipeline_cache_resume_and_force(self):
        csv_path = self.tmp / "mols.csv"
        csv_path.write_text(
            "id,SMILES,charge,multiplicity\n"
            "ethanol,CCO,,\n"
            "ammonium,[NH4+],,\n"
            "methyl,[CH3],,\n"
            "bad,not_a_smiles,,\n",
            encoding="utf-8",
        )
        out_path = self.tmp / "out.csv"
        work_dir = self.tmp / "work"
        argv = self._base_argv(csv_path, out_path, work_dir)
        env = {"FAKE_MOPAC_FAIL_CHARGES": "1"}

        rc, stdout, stderr = self._run(argv, env)
        self.assertEqual(rc, 0, stderr)
        self.assertIn("Done: wrote 4 row(s)", stdout)
        self.assertIn("[27 QM + 28 surface descriptors]", stdout)
        self.assertIn("EPS=78.4 (Water), 9.86 (Octanol)", stdout)
        self.assertTrue(out_path.is_file())

        # Invocation counts: 2 MOPAC per valid molecule (6), 2 ORCA/Multiwfn/orca_2mkl
        # for ethanol + methyl (ammonium MOPAC fails and skips downstream).
        self.assertEqual(self._count("mopac"), 6)
        self.assertEqual(self._count("orca"), 4)
        self.assertEqual(self._count("orca_2mkl"), 4)
        self.assertEqual(self._count("multiwfn"), 4)
        mopac_lines = [ln for ln in self._log_lines() if ln.startswith("mopac ")]
        self.assertEqual(sum(1 for ln in mopac_lines if "eps=78.4 " in ln), 3)
        self.assertEqual(sum(1 for ln in mopac_lines if "eps=9.86 " in ln), 3)

        df = pd.read_csv(out_path)
        # 20 metadata + 27 QM + 28 surface = 75 columns
        self.assertEqual(len(df.columns), 75)
        desc_cols = expected_descriptor_columns()
        self.assertEqual(len(desc_cols), 55)
        self.assertEqual(list(df.columns), META_COLUMNS + desc_cols)

        self.assertEqual(
            dict(zip(df["id"], df["status"])),
            {"ethanol": "ok", "ammonium": "failed", "methyl": "ok", "bad": "failed"},
        )

        # ---------------- ethanol: all 27 QM + 28 surface values ----------------
        etoh = self._row(df, "ethanol")
        self.assertEqual(etoh["polar_status"], "ok")
        self.assertEqual(etoh["nonpolar_status"], "ok")
        self.assertTrue(pd.isna(etoh["error"]))
        self.assertEqual(etoh["smiles_canonical"], "CCO")
        self.assertEqual(int(etoh["charge"]), 0)
        self.assertEqual(int(etoh["multiplicity"]), 1)
        self.assertEqual(etoh["polar_solvent"], "Water")
        self.assertAlmostEqual(etoh["polar_eps"], 78.4)
        self.assertEqual(etoh["polar_smd_solvent"], "WATER")
        self.assertEqual(etoh["nonpolar_solvent"], "Octanol")
        self.assertAlmostEqual(etoh["nonpolar_eps"], 9.86)
        self.assertEqual(etoh["nonpolar_smd_solvent"], "1-OCTANOL")
        self.assertEqual(etoh["mopac_method"], "PM7")
        self.assertEqual(etoh["qm_method"], "B3LYP")
        self.assertEqual(etoh["qm_basis"], "def2-TZVP")

        self._assert_solvent_qm(etoh, "Water", WATER_RAW)
        self._assert_solvent_qm(etoh, "Octanol", NONPOLAR_RAW)
        delta_expected = round(NONPOLAR_RAW["E_Ha"] - WATER_RAW["E_Ha"], 8)
        self.assertAlmostEqual(etoh["Delta_E_Octanol_minus_Water_Ha"], delta_expected, places=8)
        self._assert_surface(etoh, "Water", WATER_SURFACE)
        self._assert_surface(etoh, "Octanol", NONPOLAR_SURFACE)

        # ---------------- ammonium: MOPAC fails in both solvents ------------------
        nh4 = self._row(df, "ammonium")
        self.assertEqual(nh4["polar_status"], "failed")
        self.assertEqual(nh4["nonpolar_status"], "failed")
        self.assertIn("SCF FIELD NOT ACHIEVED", nh4["polar_error"])
        self.assertIn("SCF FIELD NOT ACHIEVED", nh4["nonpolar_error"])
        self.assertIn("Polar:", nh4["error"])
        self.assertIn("Nonpolar:", nh4["error"])
        self.assertNotIn("ORCA", nh4["polar_error"])
        self.assertTrue(pd.isna(nh4["E_Water_Ha"]))
        self.assertTrue(pd.isna(nh4["MPI_Water_kcal_mol"]))
        self.assertFalse((work_dir / "0002_ammonium" / "water" / "orca").exists())

        # ---------------- methyl radical: open-shell inputs ------------------------
        me = self._row(df, "methyl")
        self.assertEqual(me["polar_status"], "ok")
        self.assertEqual(me["nonpolar_status"], "ok")
        self.assertEqual(int(me["multiplicity"]), 2)
        se = (work_dir / "0003_methyl" / "water" / "mopac" / "job.mop").read_text(encoding="utf-8").splitlines()[0]
        self.assertIn("MS=0.5", se)
        self.assertIn("UHF", se)
        self.assertIn("EPS=78.4", se)
        oo = (work_dir / "0003_methyl" / "octanol" / "mopac" / "job.mop").read_text(encoding="utf-8").splitlines()[0]
        self.assertIn("EPS=9.86", oo)
        water_in = (work_dir / "0003_methyl" / "water" / "orca" / "job.inp").read_text(encoding="utf-8")
        self.assertIn("* xyz 0 2", water_in)

        # ---------------- bad SMILES -------------------------------------------------
        bad = self._row(df, "bad")
        self.assertEqual(bad["status"], "failed")
        self.assertIn("preparation failed", bad["error"])
        self.assertIn("could not parse SMILES", bad["error"])
        self.assertEqual(bad["polar_status"], "not_run")
        self.assertEqual(bad["nonpolar_status"], "not_run")
        self.assertTrue(pd.isna(bad["charge"]))
        self.assertFalse((work_dir / "0004_bad").exists())

        # ---------------- input files: EPS, SMD, method/basis, geometry ------------
        _, geom_xyz = read_xyz(
            (work_dir / "0001_ethanol" / "geom.xyz").read_text(encoding="utf-8")
        )
        water_mop = (work_dir / "0001_ethanol" / "water" / "mopac" / "job.mop").read_text(encoding="utf-8").splitlines()[0]
        oct_mop = (work_dir / "0001_ethanol" / "octanol" / "mopac" / "job.mop").read_text(encoding="utf-8").splitlines()[0]
        self.assertEqual(water_mop, "PM7 EPS=78.4 XYZ CHARGE=0 MS=0 THREADS=1 EF GNORM=1.0")
        self.assertEqual(oct_mop, "PM7 EPS=9.86 XYZ CHARGE=0 MS=0 THREADS=1 EF GNORM=1.0")

        # RDKit geometry is shifted in MOPAC by EPS * 1e-4 per solvent.
        water_in = (work_dir / "0001_ethanol" / "water" / "orca" / "job.inp").read_text(encoding="utf-8")
        oct_in = (work_dir / "0001_ethanol" / "octanol" / "orca" / "job.inp").read_text(encoding="utf-8")
        for text, shift in ((water_in, 0.00784), (oct_in, 0.000986)):
            lines = text.splitlines()
            self.assertEqual(lines[0], "! B3LYP def2-TZVP TightSCF")
            self.assertIn("%pal nprocs 2 end", lines)
            self.assertIn("%maxcore 2000", lines)  # 4000 MB / 2 threads
            self.assertIn("%cpcm", lines)
            self.assertIn("  smd true", lines)
            self.assertIn("* xyz 0 1", lines)
            coords = orca_input_coords(text)
            self.assertEqual(len(coords), len(geom_xyz))
            for (gx, gy, gz), (qx, qy, qz) in zip(geom_xyz, coords):
                self.assertAlmostEqual(qx, gx + shift, places=7)
                self.assertAlmostEqual(qy, gy, places=8)
                self.assertAlmostEqual(qz, gz, places=8)
        self.assertIn('  SMDSOLVENT "WATER"', water_in)
        self.assertIn('  SMDSOLVENT "1-OCTANOL"', oct_in)

        # ORCA writes to stdout; the runner must capture it as job.out + job.err.
        for solv in ("water", "octanol"):
            orca_dir_s = work_dir / "0001_ethanol" / solv / "orca"
            orca_out = (orca_dir_s / "job.out").read_text(encoding="utf-8")
            self.assertIn("TOTAL SCF ENERGY", orca_out)
            self.assertIn("****ORCA TERMINATED NORMALLY****", orca_out)
            self.assertTrue((orca_dir_s / "job.err").is_file())

        # Surface workflow logs kept; scratch removed after each solvent.
        for solv in ("water", "octanol"):
            sdir = work_dir / "0001_ethanol" / solv / "surface"
            self.assertTrue((sdir / "multiwfn.out").is_file())
            self.assertTrue((sdir / "multiwfn_commands.txt").is_file())
            self.assertFalse((sdir / "scratch").exists())
        # orca_2mkl was invoked with -molden; Multiwfn received the full menu.
        o2m_lines = [ln for ln in self._log_lines() if ln.startswith("orca_2mkl ")]
        self.assertTrue(all("args=-molden" in ln for ln in o2m_lines))
        mw_lines = [ln for ln in self._log_lines() if ln.startswith("multiwfn ")]
        self.assertTrue(all("first=12" in ln and "has_iso=1" in ln and "has_grid=1" in ln and "has_q=1" in ln for ln in mw_lines))
        self.assertEqual(sum(1 for ln in mw_lines if "nt=2" in ln), 4)

        # ---------------- cache: successful stages reused; failed stages retried ---
        before = {k: self._count(k) for k in ("mopac", "orca", "orca_2mkl", "multiwfn")}
        rc2, stdout2, stderr2 = self._run(argv, env)
        self.assertEqual(rc2, 0, stderr2)
        self.assertIn("Done: wrote 4 row(s)", stdout2)
        after = {k: self._count(k) for k in before}
        # Only ammonium's failed MOPAC stages are retried.
        self.assertEqual(after["mopac"] - before["mopac"], 2)
        self.assertEqual(after["orca"] - before["orca"], 0)
        self.assertEqual(after["orca_2mkl"] - before["orca_2mkl"], 0)
        self.assertEqual(after["multiwfn"] - before["multiwfn"], 0)
        df2 = pd.read_csv(out_path)
        self.assertEqual(dict(zip(df2["id"], df2["status"])), dict(zip(df["id"], df["status"])))
        self.assertAlmostEqual(
            self._row(df2, "ethanol")["Delta_E_Octanol_minus_Water_Ha"], delta_expected, places=8
        )

        # ---------------- --force recomputes every stage ---------------------------
        before = {k: self._count(k) for k in before}
        rc3, _, stderr3 = self._run(argv + ["--force"], env)
        self.assertEqual(rc3, 0, stderr3)
        self.assertEqual(self._count("mopac") - before["mopac"], 6)
        self.assertEqual(self._count("orca") - before["orca"], 4)
        self.assertEqual(self._count("orca_2mkl") - before["orca_2mkl"], 4)
        self.assertEqual(self._count("multiwfn") - before["multiwfn"], 4)


class TestPartialFailuresAndResume(PipelineTestBase):
    def test_orca_failure_one_solvent_then_resume(self):
        csv_path = self.tmp / "one.csv"
        csv_path.write_text("id,SMILES\nethanol,CCO\n", encoding="utf-8")
        out_path = self.tmp / "out.csv"
        work_dir = self.tmp / "work"
        argv = self._base_argv(csv_path, out_path, work_dir)

        # Octanol ORCA fails; water completes.
        rc, _, stderr = self._run(argv, {"FAKE_ORCA_FAIL_SOLVENTS": "1-octanol"})
        self.assertEqual(rc, 0, stderr)
        df = pd.read_csv(out_path)
        row = self._row(df, "ethanol")
        self.assertEqual(row["status"], "partial")
        self.assertEqual(row["polar_status"], "ok")
        self.assertEqual(row["nonpolar_status"], "failed")
        self.assertIn("ORCA exited with code 1", row["nonpolar_error"])
        self.assertIn("error termination", row["nonpolar_error"])
        self.assertIn("Nonpolar:", row["error"])
        self.assertNotIn("Polar:", row["error"])
        self.assertAlmostEqual(row["E_Water_Ha"], round(WATER_RAW["E_Ha"], 8), places=8)
        self._assert_surface(row, "Water", WATER_SURFACE)
        self.assertTrue(pd.isna(row["E_Octanol_Ha"]))
        self.assertTrue(pd.isna(row["MPI_Octanol_kcal_mol"]))
        self.assertTrue(pd.isna(row["Delta_E_Octanol_minus_Water_Ha"]))
        self.assertEqual(self._count("mopac"), 2)
        self.assertEqual(self._count("orca"), 2)
        self.assertEqual(self._count("orca_2mkl"), 1)
        self.assertEqual(self._count("multiwfn"), 1)

        # Rerun without the ORCA failure: cached stages reused, only octanol ORCA+surface run.
        before = {k: self._count(k) for k in ("mopac", "orca", "orca_2mkl", "multiwfn")}
        rc2, _, stderr2 = self._run(argv)
        self.assertEqual(rc2, 0, stderr2)
        self.assertEqual(self._count("mopac") - before["mopac"], 0)
        self.assertEqual(self._count("orca") - before["orca"], 1)
        self.assertEqual(self._count("orca_2mkl") - before["orca_2mkl"], 1)
        self.assertEqual(self._count("multiwfn") - before["multiwfn"], 1)
        df2 = pd.read_csv(out_path)
        row2 = self._row(df2, "ethanol")
        self.assertEqual(row2["status"], "ok")
        self.assertEqual(row2["nonpolar_status"], "ok")
        self.assertTrue(pd.isna(row2["error"]))
        self._assert_solvent_qm(row2, "Octanol", NONPOLAR_RAW)
        self._assert_surface(row2, "Octanol", NONPOLAR_SURFACE)
        self.assertAlmostEqual(
            row2["Delta_E_Octanol_minus_Water_Ha"],
            round(NONPOLAR_RAW["E_Ha"] - WATER_RAW["E_Ha"], 8),
            places=8,
        )

    def test_surface_failure_is_partial_and_only_surface_reruns(self):
        csv_path = self.tmp / "one.csv"
        csv_path.write_text("id,SMILES\nethanol,CCO\n", encoding="utf-8")
        out_path = self.tmp / "out_surf.csv"
        work_dir = self.tmp / "work_surf"
        argv = self._base_argv(csv_path, out_path, work_dir)

        rc, _, stderr = self._run(argv, {"FAKE_MULTIWFN_FAIL_SOLVENTS": "water"})
        self.assertEqual(rc, 0, stderr)
        df = pd.read_csv(out_path)
        row = self._row(df, "ethanol")
        self.assertEqual(row["status"], "partial")
        self.assertEqual(row["polar_status"], "partial")
        self.assertEqual(row["nonpolar_status"], "ok")
        self.assertIn("Multiwfn", row["polar_error"])
        self.assertIn("Polar:", row["error"])
        # QM values for water are present, surface values are missing.
        self._assert_solvent_qm(row, "Water", WATER_RAW)
        self._assert_solvent_qm(row, "Octanol", NONPOLAR_RAW)
        self.assertTrue(pd.isna(row["MPI_Water_kcal_mol"]))
        self.assertTrue(pd.isna(row["Volume_Water_Bohr3"]))
        self._assert_surface(row, "Octanol", NONPOLAR_SURFACE)
        self.assertAlmostEqual(
            row["Delta_E_Octanol_minus_Water_Ha"],
            round(NONPOLAR_RAW["E_Ha"] - WATER_RAW["E_Ha"], 8),
            places=8,
        )
        self.assertEqual(self._count("orca"), 2)
        self.assertEqual(self._count("orca_2mkl"), 2)
        self.assertEqual(self._count("multiwfn"), 2)

        before = {k: self._count(k) for k in ("mopac", "orca", "orca_2mkl", "multiwfn")}
        rc2, _, stderr2 = self._run(argv)
        self.assertEqual(rc2, 0, stderr2)
        self.assertEqual(self._count("mopac") - before["mopac"], 0)
        self.assertEqual(self._count("orca") - before["orca"], 0)
        self.assertEqual(self._count("orca_2mkl") - before["orca_2mkl"], 1)
        self.assertEqual(self._count("multiwfn") - before["multiwfn"], 1)
        row2 = self._row(pd.read_csv(out_path), "ethanol")
        self.assertEqual(row2["status"], "ok")
        self._assert_surface(row2, "Water", WATER_SURFACE)
        self.assertTrue(all(not pd.isna(row2[QM_COLUMN_TEMPLATES[k].format(s="Water")]) for k in QM_VALUE_KEYS))

    def test_orca_incomplete_output_rc0_is_reported(self):
        csv_path = self.tmp / "one.csv"
        csv_path.write_text("id,SMILES\nethanol,CCO\n", encoding="utf-8")
        out_path = self.tmp / "out_bad.csv"
        work_dir = self.tmp / "work_bad"
        argv = self._base_argv(csv_path, out_path, work_dir)
        rc, _, stderr = self._run(argv, {"FAKE_ORCA_BAD_OUTPUT_SOLVENTS": "water"})
        self.assertEqual(rc, 0, stderr)
        row = self._row(pd.read_csv(out_path), "ethanol")
        self.assertEqual(row["status"], "partial")
        self.assertEqual(row["polar_status"], "failed")
        self.assertEqual(row["nonpolar_status"], "ok")
        self.assertIn("ORCA output could not be parsed", row["polar_error"])
        self.assertIn("SCF NOT CONVERGED", row["polar_error"])
        self.assertTrue(pd.isna(row["E_Water_Ha"]))
        self.assertTrue(pd.isna(row["Delta_E_Octanol_minus_Water_Ha"]))
        # No surface analysis should be attempted for the failed water ORCA job.
        self.assertEqual(self._count("orca_2mkl"), 1)
        self.assertEqual(self._count("multiwfn"), 1)

    def test_fallback_rdkit_geometry_when_mopac_fails(self):
        csv_path = self.tmp / "nh4.csv"
        csv_path.write_text("id,SMILES\nammonium,[NH4+]\n", encoding="utf-8")
        out_path = self.tmp / "out_nh4.csv"
        work_dir = self.tmp / "work_nh4"
        argv = self._base_argv(csv_path, out_path, work_dir, extra=["--fallback-rdkit"])
        rc, _, stderr = self._run(argv, {"FAKE_MOPAC_FAIL_CHARGES": "1"})
        self.assertEqual(rc, 0, stderr)
        row = self._row(pd.read_csv(out_path), "ammonium")
        self.assertEqual(row["status"], "partial")
        self.assertEqual(row["polar_status"], "partial")
        self.assertEqual(row["nonpolar_status"], "partial")
        self.assertIn("MOPAC:", row["polar_error"])
        self.assertIn("SCF FIELD NOT ACHIEVED", row["polar_error"])
        # ORCA + surface values were still produced on the RDKit geometry.
        self._assert_solvent_qm(row, "Water", WATER_RAW)
        self._assert_solvent_qm(row, "Octanol", NONPOLAR_RAW)
        self._assert_surface(row, "Water", WATER_SURFACE)
        self._assert_surface(row, "Octanol", NONPOLAR_SURFACE)
        self.assertAlmostEqual(
            row["Delta_E_Octanol_minus_Water_Ha"],
            round(NONPOLAR_RAW["E_Ha"] - WATER_RAW["E_Ha"], 8),
            places=8,
        )
        # Geometry used by ORCA is the unshifted RDKit geometry.
        _, geom_xyz = read_xyz((work_dir / "0001_ammonium" / "geom.xyz").read_text(encoding="utf-8"))
        water_in = (work_dir / "0001_ammonium" / "water" / "orca" / "job.inp").read_text(encoding="utf-8")
        self.assertIn("* xyz 1 1", water_in)
        for (gx, gy, gz), (qx, qy, qz) in zip(geom_xyz, orca_input_coords(water_in)):
            self.assertAlmostEqual(qx, gx, places=7)
            self.assertAlmostEqual(qy, gy, places=7)
            self.assertAlmostEqual(qz, gz, places=7)
        self.assertEqual(self._count("mopac"), 2)
        self.assertEqual(self._count("orca"), 2)
        self.assertEqual(self._count("orca_2mkl"), 2)
        self.assertEqual(self._count("multiwfn"), 2)


class TestOptionsAndSolvents(PipelineTestBase):
    def test_custom_solvent_pair_method_basis_keywords_extra(self):
        csv_path = self.tmp / "one.csv"
        csv_path.write_text("id,SMILES\nethanol,CCO\n", encoding="utf-8")
        out_path = self.tmp / "out_hexane.csv"
        work_dir = self.tmp / "work_hexane"
        argv = self._base_argv(
            csv_path,
            out_path,
            work_dir,
            extra=[
                "--polar", "water",
                "--nonpolar", "hexane:1.89:N-HEXANE",
                "--mopac-method", "PM6",
                "--mopac-keywords", "EF GNORM=0.5",
                "--qm-method", "b3lyp-d3bj",
                "--qm-basis", "def2-SVP RIJCOSX def2/J",
                "--qm-extra", "CHELPG",
            ],
        )
        rc, _, stderr = self._run(argv)
        self.assertEqual(rc, 0, stderr)
        df = pd.read_csv(out_path)
        # 20 metadata + 55 descriptor columns, now suffixed Water / Hexane.
        self.assertEqual(len(df.columns), 75)
        self.assertEqual(list(df.columns), META_COLUMNS + expected_descriptor_columns("Water", "Hexane"))
        row = self._row(df, "ethanol")
        self.assertEqual(row["status"], "ok")
        self.assertEqual(row["polar_solvent"], "Water")
        self.assertEqual(row["nonpolar_solvent"], "Hexane")
        self.assertAlmostEqual(row["nonpolar_eps"], 1.89)
        self.assertEqual(row["nonpolar_smd_solvent"], "N-HEXANE")
        self.assertEqual(row["mopac_method"], "PM6")
        self.assertEqual(row["qm_method"], "B3LYP D3BJ")
        self.assertEqual(row["qm_basis"], "def2-SVP RIJCOSX def2/J")
        self._assert_solvent_qm(row, "Water", WATER_RAW)
        self._assert_solvent_qm(row, "Hexane", NONPOLAR_RAW)
        self._assert_surface(row, "Water", WATER_SURFACE)
        self._assert_surface(row, "Hexane", NONPOLAR_SURFACE)
        self.assertAlmostEqual(
            row["Delta_E_Hexane_minus_Water_Ha"],
            round(NONPOLAR_RAW["E_Ha"] - WATER_RAW["E_Ha"], 8),
            places=8,
        )

        water_mop = (work_dir / "0001_ethanol" / "water" / "mopac" / "job.mop").read_text(encoding="utf-8").splitlines()[0]
        hex_mop = (work_dir / "0001_ethanol" / "hexane" / "mopac" / "job.mop").read_text(encoding="utf-8").splitlines()[0]
        self.assertEqual(water_mop, "PM6 EPS=78.4 XYZ CHARGE=0 MS=0 THREADS=1 EF GNORM=0.5")
        self.assertEqual(hex_mop, "PM6 EPS=1.89 XYZ CHARGE=0 MS=0 THREADS=1 EF GNORM=0.5")

        water_in = (work_dir / "0001_ethanol" / "water" / "orca" / "job.inp").read_text(encoding="utf-8")
        hex_in = (work_dir / "0001_ethanol" / "hexane" / "orca" / "job.inp").read_text(encoding="utf-8")
        self.assertEqual(
            water_in.splitlines()[0],
            "! B3LYP D3BJ def2-SVP RIJCOSX def2/J TightSCF CHELPG",
        )
        self.assertIn('  SMDSOLVENT "WATER"', water_in)
        self.assertIn('  SMDSOLVENT "N-HEXANE"', hex_in)

        # Solvent-specific MOPAC geometries: EPS * 1e-4 shifts differ.
        _, geom_xyz = read_xyz((work_dir / "0001_ethanol" / "geom.xyz").read_text(encoding="utf-8"))
        for (gx, gy, gz), (qx, qy, qz) in zip(geom_xyz, orca_input_coords(water_in)):
            self.assertAlmostEqual(qx, gx + 0.00784, places=7)
        for (gx, gy, gz), (qx, qy, qz) in zip(geom_xyz, orca_input_coords(hex_in)):
            self.assertAlmostEqual(qx, gx + 0.000189, places=7)

    def test_no_surface_rdkit_columns_legacy_softness_and_default_paths(self):
        csv_path = self.tmp / "single.csv"
        csv_path.write_text("id,SMILES\nethanol,CCO\n", encoding="utf-8")
        # No multiwfn path is required with --no-surface; output/work paths default.
        argv = [
            "--input", str(csv_path),
            "--mopac-path", str(self.eng),
            "--orca-path", str(self.eng),
            "--qm-threads", "1",
            "--no-surface",
            "--rdkit-descriptors",
            "--legacy-softness",
            "--seed", "42",
        ]
        rc, stdout, stderr = self._run(argv)
        self.assertEqual(rc, 0, stderr)
        out_path = self.tmp / "single_descriptors.csv"
        work_dir = self.tmp / "single_descriptors_work"
        self.assertTrue(out_path.is_file())
        self.assertTrue(work_dir.is_dir())
        self.assertIn("[27 QM + 0 surface descriptors]", stdout)
        self.assertIn("Done: wrote 1 row(s)", stdout)

        df = pd.read_csv(out_path)
        desc_cols = expected_descriptor_columns(surface=False)
        self.assertEqual(len(desc_cols), 27)
        self.assertEqual(
            list(df.columns),
            META_COLUMNS + desc_cols + ["rdkit_" + k for k in [
                "formula", "mol_wt", "logp", "tpsa", "hbd", "hba", "rotatable_bonds",
                "rings", "aromatic_rings", "fraction_csp3", "heavy_atoms", "heteroatoms",
                "radical_electrons",
            ]],
        )
        row = df.iloc[0]
        self.assertEqual(row["status"], "ok")
        self._assert_solvent_qm(row, "Water", WATER_RAW, expected_softness="legacy")
        self._assert_solvent_qm(row, "Octanol", NONPOLAR_RAW, expected_softness="legacy")
        self.assertEqual(row["rdkit_formula"], "C2H6O")
        self.assertEqual(int(row["rdkit_heavy_atoms"]), 3)
        self.assertAlmostEqual(float(row["rdkit_mol_wt"]), 46.069, places=3)
        # No Multiwfn / orca_2mkl calls when surface analysis is disabled.
        self.assertEqual(self._count("mopac"), 2)
        self.assertEqual(self._count("orca"), 2)
        self.assertEqual(self._count("orca_2mkl"), 0)
        self.assertEqual(self._count("multiwfn"), 0)
        # No surface scratch/internal files are created.
        self.assertFalse((work_dir / "0001_ethanol" / "water" / "surface").exists())

    def test_custom_solvent_label_columns(self):
        csv_path = self.tmp / "one.csv"
        csv_path.write_text("id,SMILES\nethanol,CCO\n", encoding="utf-8")
        out_path = self.tmp / "out_custom.csv"
        work_dir = self.tmp / "work_custom"
        argv = self._base_argv(
            csv_path,
            out_path,
            work_dir,
            extra=["--polar", "water:78.4:WATER", "--nonpolar", "my_nonpolar:12.5:N-HEXANE", "--no-surface"],
        )
        rc, _, stderr = self._run(argv)
        self.assertEqual(rc, 0, stderr)
        df = pd.read_csv(out_path)
        self.assertEqual(list(df.columns), META_COLUMNS + expected_descriptor_columns("Water", "MyNonpolar", surface=False))
        row = df.iloc[0]
        self.assertEqual(row["nonpolar_solvent"], "MyNonpolar")
        self.assertAlmostEqual(row["nonpolar_eps"], 12.5)
        self.assertEqual(row["nonpolar_smd_solvent"], "N-HEXANE")
        self.assertIn("Delta_E_MyNonpolar_minus_Water_Ha", df.columns)
        self.assertEqual(self._count("multiwfn"), 0)

    def test_open_shell_orca_input_for_radical(self):
        out_path = self.tmp / "out_rad.csv"
        work_dir = self.tmp / "work_rad"
        argv = [
            "--smiles", "[CH3]",
            "-o", str(out_path),
            "--work-dir", str(work_dir),
            "--mopac-path", str(self.eng),
            "--orca-path", str(self.eng),
            "--no-surface",
            "--qm-threads", "1",
            "--seed", "42",
        ]
        rc, _, stderr = self._run(argv)
        self.assertEqual(rc, 0, stderr)
        df = pd.read_csv(out_path)
        row = df.iloc[0]
        self.assertEqual(row["id"], "mol_0001")
        self.assertEqual(row["status"], "ok")
        self.assertEqual(int(row["multiplicity"]), 2)
        inp = (work_dir / "0001_mol_0001" / "water" / "orca" / "job.inp").read_text(encoding="utf-8")
        self.assertIn("* xyz 0 2", inp)

    def test_help_epilog_is_linux_first(self):
        from molsolvkit.cli import EPILOG

        self.assertIn("/opt/orca/orca", EPILOG)
        self.assertIn('"$HOME/mopac/build/mopac"', EPILOG)
        self.assertIn("five_drugs.csv", EPILOG)
        self.assertIn("Windows (PowerShell)", EPILOG)
        self.assertIn("molsolvkit --list-methods", EPILOG)
        self.assertIn("--input FILE / -i FILE", EPILOG)
        self.assertNotIn("--check ^", EPILOG)

    def test_help_runs_without_format_error(self):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            with self.assertRaises(SystemExit) as ctx:
                cli.main(["--help"])
        self.assertEqual(ctx.exception.code, 0)
        text = buf.getvalue()
        self.assertIn("examples (Linux/macOS", text)
        self.assertIn("%-block text", text)
        self.assertIn("--list-methods", text)

    def test_check_list_solvents_and_config_errors(self):
        rc, stdout, stderr = self._run(
            ["--check", "--mopac-path", str(self.eng), "--orca-path", str(self.eng), "--multiwfn-path", str(self.eng)]
        )
        self.assertEqual(rc, 0, stderr)
        self.assertIn("configuration check", stdout)
        self.assertIn("MOPAC EPS=78.4", stdout)
        self.assertIn("ORCA SMD \"WATER\"", stdout)
        self.assertIn("ORCA SMD \"1-OCTANOL\"", stdout)
        self.assertIn("S = 1/(2*eta)", stdout)
        self.assertIn("enabled (28 surface descriptors)", stdout)
        self.assertIn("RDKit", stdout)

        rc, stdout, _ = self._run(
            ["--check", "--mopac-path", str(self.eng), "--orca-path", str(self.eng), "--no-surface"]
        )
        self.assertEqual(rc, 0)
        self.assertIn("disabled (27 QM descriptors only)", stdout)
        self.assertIn("not required (--no-surface)", stdout)

        rc, stdout, _ = self._run(["--list-solvents"])
        self.assertEqual(rc, 0)
        self.assertIn("water", stdout)
        self.assertIn("1-OCTANOL", stdout)
        self.assertIn("N-HEXANE", stdout)

        # Missing Multiwfn without --no-surface
        rc, _, stderr = self._run(["--check", "--mopac-path", str(self.eng), "--orca-path", str(self.eng)])
        self.assertEqual(rc, 2)
        self.assertIn("Multiwfn executable not found", stderr)

        # Missing MOPAC
        rc, _, stderr = self._run(["--check", "--mopac-path", str(self.tmp / "nope.exe"), "--orca-path", str(self.eng)])
        self.assertEqual(rc, 2)
        self.assertIn("MOPAC path does not exist", stderr)

        # Same solvent names
        rc, _, stderr = self._run(
            ["--check", "--mopac-path", str(self.eng), "--orca-path", str(self.eng), "--multiwfn-path", str(self.eng),
             "--nonpolar", "water"]
        )
        self.assertEqual(rc, 2)
        self.assertIn("different solvent names", stderr)

        # Unknown preset
        rc, _, stderr = self._run(
            ["--check", "--mopac-path", str(self.eng), "--orca-path", str(self.eng), "--multiwfn-path", str(self.eng),
             "--nonpolar", "unobtainium"]
        )
        self.assertEqual(rc, 2)
        self.assertIn("unknown solvent preset", stderr)

        # No input
        rc, _, stderr = self._run(
            ["--mopac-path", str(self.eng), "--orca-path", str(self.eng), "--multiwfn-path", str(self.eng)]
        )
        self.assertEqual(rc, 2)
        self.assertIn("give an input FILE", stderr)
        self.assertIn("--smiles", stderr)

    def test_list_methods(self):
        rc, stdout, stderr = self._run(["--list-methods"])
        self.assertEqual(rc, 0, stderr)
        self.assertIn("MOPAC Hamiltonians", stdout)
        self.assertIn("PM7", stdout)
        self.assertIn("ORCA method labels", stdout)
        self.assertIn("b3lyp", stdout)
        self.assertIn("B3LYP D3BJ", stdout)
        self.assertIn("def2-TZVP", stdout)
        self.assertIn("def2-SVP", stdout)
        self.assertIn("RIJCOSX def2/J", stdout)
        self.assertIn("--list-solvents", stdout)

    def test_positional_and_short_input_forms(self):
        csv_path = self.tmp / "one.csv"
        csv_path.write_text("id,SMILES\nethanol,CCO\n", encoding="utf-8")

        common = [
            "--mopac-path", str(self.eng),
            "--orca-path", str(self.eng),
            "--no-surface",
            "--qm-threads", "1",
            "--seed", "42",
        ]
        # 1) positional input file
        out1, work1 = self.tmp / "pos.csv", self.tmp / "pos_work"
        rc, _, stderr = self._run([str(csv_path), "-o", str(out1), "--work-dir", str(work1)] + common)
        self.assertEqual(rc, 0, stderr)
        df1 = pd.read_csv(out1)
        self.assertEqual(df1.shape, (1, 47))
        self.assertEqual(df1.iloc[0]["id"], "ethanol")
        self.assertEqual(df1.iloc[0]["status"], "ok")

        # 2) -i short option
        out2, work2 = self.tmp / "short.csv", self.tmp / "short_work"
        rc2, _, stderr2 = self._run(["-i", str(csv_path), "-o", str(out2), "--work-dir", str(work2)] + common)
        self.assertEqual(rc2, 0, stderr2)
        df2 = pd.read_csv(out2)
        self.assertEqual(df2.shape, (1, 47))
        self.assertEqual(df2.iloc[0]["status"], "ok")

        # 3) --input long option still works
        out3, work3 = self.tmp / "long.csv", self.tmp / "long_work"
        rc3, _, stderr3 = self._run(["--input", str(csv_path), "-o", str(out3), "--work-dir", str(work3)] + common)
        self.assertEqual(rc3, 0, stderr3)
        self.assertEqual(pd.read_csv(out3).iloc[0]["status"], "ok")

    def test_conflicting_input_forms(self):
        csv_path = self.tmp / "one.csv"
        csv_path.write_text("id,SMILES\nethanol,CCO\n", encoding="utf-8")
        common = ["--mopac-path", str(self.eng), "--orca-path", str(self.eng), "--no-surface"]

        rc, _, stderr = self._run([str(csv_path), "--input", str(csv_path)] + common)
        self.assertEqual(rc, 2)
        self.assertIn("not both", stderr)

        rc, _, stderr = self._run([str(csv_path), "--smiles", "CCO"] + common)
        self.assertEqual(rc, 2)
        self.assertIn("not both", stderr)

        rc, _, stderr = self._run(["--input", str(csv_path), "--smiles", "CCO"] + common)
        self.assertEqual(rc, 2)  # argparse mutually exclusive group
        self.assertIn("not allowed with argument", stderr)


if __name__ == "__main__":
    unittest.main()
