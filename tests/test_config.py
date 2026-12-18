import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from molsolvkit.config import (
    ConfigError,
    build_run_env,
    format_solvent_table,
    parse_solvent_pair,
    parse_solvent_spec,
    resolve_engine_paths,
    resolve_orca_2mkl,
    resolve_program,
)


def _touch(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("fake", encoding="utf-8")
    return path


class TestResolveProgram(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def test_file_and_directory(self):
        exe = _touch(self.tmp / "MOPAC2016.exe")
        self.assertEqual(resolve_program(str(exe), "mopac"), str(exe.resolve()))
        self.assertEqual(resolve_program(str(self.tmp), "mopac"), str(exe.resolve()))

    def test_multiwfn_and_orca_candidates(self):
        d = self.tmp / "bin"
        mw = _touch(d / "Multiwfn_noGUI.exe")
        orca = _touch(d / "orca.exe")
        o2m = _touch(d / "orca_2mkl.exe")
        self.assertEqual(resolve_program(str(d), "multiwfn"), str(mw.resolve()))
        self.assertEqual(resolve_program(str(d), "orca"), str(orca.resolve()))
        self.assertEqual(resolve_program(str(d), "orca_2mkl"), str(o2m.resolve()))

    def test_missing_directory(self):
        with self.assertRaises(ConfigError):
            resolve_program(str(self.tmp / "nope"), "mopac")
        with self.assertRaises(ConfigError):
            resolve_program(str(self.tmp), "mopac")


class TestResolveEnginePaths(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.eng = self.tmp / "engines"
        self.mopac = _touch(self.eng / "MOPAC2016.exe")
        self.orca = _touch(self.eng / "orca.exe")
        self.o2m = _touch(self.eng / "orca_2mkl.exe")
        self.mw = _touch(self.eng / "Multiwfn_noGUI.exe")

    def tearDown(self):
        self._tmp.cleanup()

    def test_full_configuration_from_directories(self):
        p = resolve_engine_paths(
            mopac_path=str(self.eng),
            orca_path=str(self.eng),
            multiwfn_path=str(self.eng),
        )
        self.assertEqual(p.mopac, str(self.mopac.resolve()))
        self.assertEqual(p.orca, str(self.orca.resolve()))
        self.assertEqual(p.orca_2mkl, str(self.o2m.resolve()))
        self.assertEqual(p.multiwfn, str(self.mw.resolve()))

    def test_no_surface_does_not_require_multiwfn_or_orca2mkl(self):
        p = resolve_engine_paths(
            mopac_path=str(self.mopac),
            orca_path=str(self.orca),
            require_surface=False,
        )
        self.assertIsNone(p.orca_2mkl)
        self.assertIsNone(p.multiwfn)

    def test_surface_requires_multiwfn(self):
        with self.assertRaises(ConfigError) as ctx:
            resolve_engine_paths(mopac_path=str(self.mopac), orca_path=str(self.orca))
        self.assertIn("Multiwfn", str(ctx.exception))

    def test_surface_requires_orca_2mkl(self):
        orca_only = self.tmp / "orca_only"
        orca = _touch(orca_only / "orca.exe")
        with mock.patch("molsolvkit.config._auto_detect", return_value=None):
            with self.assertRaises(ConfigError) as ctx:
                resolve_engine_paths(
                    mopac_path=str(self.mopac),
                    orca_path=str(orca),
                    multiwfn_path=str(self.mw),
                )
        self.assertIn("orca_2mkl", str(ctx.exception))

    def test_explicit_orca_2mkl_elsewhere(self):
        other = self.tmp / "other"
        o2m = _touch(other / "orca_2mkl")
        with mock.patch("molsolvkit.config._auto_detect", return_value=None):
            resolved = resolve_orca_2mkl(str(other), str(self.orca))
        self.assertEqual(resolved, str(o2m.resolve()))

    def test_missing_mopac_and_orca(self):
        with self.assertRaises(ConfigError):
            resolve_engine_paths(orca_path=str(self.orca), multiwfn_path=str(self.mw))
        with self.assertRaises(ConfigError):
            resolve_engine_paths(mopac_path=str(self.mopac), multiwfn_path=str(self.mw))


class TestSolventSpecs(unittest.TestCase):
    def test_presets(self):
        w = parse_solvent_spec("water", "polar")
        self.assertEqual((w.label, w.display, w.eps, w.smd), ("water", "Water", 78.4, "WATER"))
        o = parse_solvent_spec("octanol", "nonpolar")
        self.assertEqual((o.label, o.display, o.eps, o.smd), ("octanol", "Octanol", 9.86, "1-OCTANOL"))
        self.assertEqual(parse_solvent_spec("1-octanol", "nonpolar"), o)
        self.assertEqual(parse_solvent_spec("EtOH", "polar").smd, "ETHANOL")  # alias, case-insensitive
        hexane = parse_solvent_spec("n-hexane", "nonpolar")
        self.assertEqual((hexane.label, hexane.display, hexane.eps, hexane.smd), ("hexane", "Hexane", 1.89, "N-HEXANE"))

    def test_full_spec_and_overrides(self):
        s = parse_solvent_spec("water:78.4:WATER", "polar")
        self.assertEqual((s.label, s.display, s.eps, s.smd), ("water", "Water", 78.4, "WATER"))
        s = parse_solvent_spec("octanol:9.86:1-OCTANOL", "nonpolar")
        self.assertEqual((s.label, s.display, s.eps, s.smd), ("octanol", "Octanol", 9.86, "1-OCTANOL"))
        s = parse_solvent_spec("hexane:2.0:N-HEXANE", "nonpolar")
        self.assertEqual((s.label, s.eps, s.smd), ("hexane", 2.0, "N-HEXANE"))
        s = parse_solvent_spec("hexane:2.0", "nonpolar")  # preset supplies the SMD name
        self.assertEqual((s.label, s.eps, s.smd), ("hexane", 2.0, "N-HEXANE"))
        s = parse_solvent_spec("my_sol:12.5:CUSTOM SMD", "polar")
        self.assertEqual((s.label, s.display, s.eps, s.smd), ("my_sol", "MySol", 12.5, "CUSTOM SMD"))

    def test_invalid_specs(self):
        for spec in ["", "unobtainium", "water:abc:WATER", "water:0:WATER", "water:-5:WATER", "foo:9.0", "water:78.4:"]:
            with self.subTest(spec=spec):
                with self.assertRaises(ConfigError):
                    parse_solvent_spec(spec, "polar")

    def test_pair_must_have_distinct_names(self):
        with self.assertRaises(ConfigError):
            parse_solvent_pair("water", "water")
        with self.assertRaises(ConfigError):
            parse_solvent_pair("octanol", "1-octanol")
        p, n = parse_solvent_pair("water", "hexane")
        self.assertEqual((p.display, n.display), ("Water", "Hexane"))

    def test_table(self):
        table = format_solvent_table()
        self.assertIn("water", table)
        self.assertIn("1-OCTANOL", table)
        self.assertIn("N-HEXANE", table)


class TestBuildRunEnv(unittest.TestCase):
    def test_prepends_executable_directory(self):
        with tempfile.TemporaryDirectory() as td:
            exe = _touch(Path(td) / "orca" / "orca.exe")
            with mock.patch.dict(os.environ, {"PATH": "/usr/bin"}, clear=True):
                env = build_run_env(str(exe), "orca")
            first = env["PATH"].split(os.pathsep)[0]
            self.assertEqual(Path(first).resolve(), exe.parent.resolve())

    def test_multiwfn_stacksize_defaults(self):
        with tempfile.TemporaryDirectory() as td:
            exe = _touch(Path(td) / "Multiwfn_noGUI.exe")
            with mock.patch.dict(os.environ, {"PATH": "/usr/bin"}, clear=True):
                env = build_run_env(str(exe), "multiwfn")
            self.assertEqual(env["OMP_STACKSIZE"], "2000M")
            self.assertEqual(env["KMP_STACKSIZE"], "2000M")
            with mock.patch.dict(os.environ, {"PATH": "/usr/bin", "OMP_STACKSIZE": "500M"}, clear=True):
                env2 = build_run_env(str(exe), "multiwfn")
            self.assertEqual(env2["OMP_STACKSIZE"], "500M")


if __name__ == "__main__":
    unittest.main()
