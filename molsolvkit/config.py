"""Locating external programs, configuring solvents and building run environments."""

from __future__ import annotations

import math
import os
import re
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple


class ConfigError(Exception):
    """Raised for invalid engine paths, solvent specifications or configuration."""


# ---------------------------------------------------------------------------
# External executables
# ---------------------------------------------------------------------------

MOPAC_CANDIDATES = [
    "mopac.exe",
    "MOPAC2016.exe",
    "mopac2016.exe",
    "MOPAC.exe",
    "mopac",
    "mopac2016",
    "MOPAC2016",
    "mopac.cmd",
    "mopac.bat",
]
ORCA_CANDIDATES = ["orca.exe", "orca", "orca.cmd", "orca.bat"]
ORCA_2MKL_CANDIDATES = ["orca_2mkl.exe", "orca_2mkl", "orca_2mkl.cmd", "orca_2mkl.bat"]
MULTIWFN_CANDIDATES = [
    "Multiwfn_noGUI.exe",
    "Multiwfn.exe",
    "Multiwfn_noGUI",
    "Multiwfn",
    "multiwfn_noGUI.exe",
    "multiwfn.exe",
    "Multiwfn_noGUI.py",
    "Multiwfn.py",
    "Multiwfn_noGUI.cmd",
    "Multiwfn.cmd",
]

ENGINE_CANDIDATES = {
    "mopac": MOPAC_CANDIDATES,
    "orca": ORCA_CANDIDATES,
    "orca_2mkl": ORCA_2MKL_CANDIDATES,
    "multiwfn": MULTIWFN_CANDIDATES,
}
ENGINE_LABELS = {
    "mopac": "MOPAC",
    "orca": "ORCA",
    "orca_2mkl": "orca_2mkl",
    "multiwfn": "Multiwfn",
}


@dataclass
class EnginePaths:
    mopac: str
    orca: str
    orca_2mkl: Optional[str]
    multiwfn: Optional[str]


def _auto_detect(engine: str) -> Optional[str]:
    for name in ENGINE_CANDIDATES[engine]:
        found = shutil.which(name)
        if found:
            return str(Path(found).resolve())
    return None


def resolve_program(path_value: Optional[str], engine: str) -> Optional[str]:
    """Resolve an engine executable from a file path, installation dir, or PATH.

    Returns None when path_value is empty and nothing is found on PATH.
    """
    candidates = ENGINE_CANDIDATES[engine]
    label = ENGINE_LABELS[engine]

    if path_value:
        raw = os.path.expandvars(os.path.expanduser(str(path_value).strip().strip('"')))
        p = Path(raw)
        if p.is_file():
            return str(p.resolve())
        if p.is_dir():
            for name in candidates:
                c = p / name
                if c.is_file():
                    return str(c.resolve())
            raise ConfigError(
                f"{label} executable not found in directory '{p}'. Tried: {', '.join(candidates)}"
            )
        raise ConfigError(f"{label} path does not exist: '{raw}'")

    return _auto_detect(engine)


def resolve_orca_2mkl(explicit_path: Optional[str], orca_exe: str) -> Optional[str]:
    """Resolve orca_2mkl: explicit path, beside ORCA, or on PATH."""
    if explicit_path:
        resolved = resolve_program(explicit_path, "orca_2mkl")
        if resolved is None:
            raise ConfigError(
                "orca_2mkl executable not found. Pass --orca-2mkl PATH (orca_2mkl / orca_2mkl.exe)."
            )
        return resolved

    orca_dir = Path(orca_exe).resolve().parent
    for name in ORCA_2MKL_CANDIDATES:
        c = orca_dir / name
        if c.is_file():
            return str(c.resolve())

    found = _auto_detect("orca_2mkl")
    return found


def resolve_engine_paths(
    mopac_path: Optional[str] = None,
    orca_path: Optional[str] = None,
    multiwfn_path: Optional[str] = None,
    orca_2mkl_path: Optional[str] = None,
    require_surface: bool = True,
) -> EnginePaths:
    """Validate and resolve MOPAC, ORCA, orca_2mkl and Multiwfn executables."""
    mopac = resolve_program(mopac_path, "mopac")
    if mopac is None:
        raise ConfigError(
            "MOPAC executable not found. Pass --mopac-path PATH (mopac / mopac.exe / "
            "MOPAC2016.exe / installation directory) or add MOPAC to your PATH."
        )

    orca = resolve_program(orca_path, "orca")
    if orca is None:
        raise ConfigError(
            "ORCA executable not found. Pass --orca-path PATH (orca / orca.exe / installation directory) "
            "or add ORCA to your PATH."
        )

    o2m: Optional[str] = None
    multiwfn: Optional[str] = None
    if require_surface:
        o2m = resolve_orca_2mkl(orca_2mkl_path, orca)
        if o2m is None:
            raise ConfigError(
                "orca_2mkl was not found beside the ORCA executable "
                f"('{Path(orca).parent}'). It ships with ORCA; pass --orca-2mkl PATH explicitly."
            )

        multiwfn = resolve_program(multiwfn_path, "multiwfn")
        if multiwfn is None:
            raise ConfigError(
                "Multiwfn executable not found. Pass --multiwfn-path PATH "
                "(Multiwfn_noGUI / Multiwfn_noGUI.exe / installation directory) or add it to PATH. "
                "Use --no-surface to run only the 27 QM descriptors."
            )
    return EnginePaths(mopac=mopac, orca=orca, orca_2mkl=o2m, multiwfn=multiwfn)


def build_run_env(exe_path: str, engine: str, scratch_dir: Optional[str] = None) -> Dict[str, str]:
    """Return an environment for running an external engine executable."""
    env = os.environ.copy()
    exe = Path(exe_path)
    extra_dirs: List[str] = [str(exe.parent)]

    if engine in ("orca", "orca_2mkl"):
        if os.name != "nt":
            lib_dir = exe.parent / "lib"
            if lib_dir.is_dir():
                old = env.get("LD_LIBRARY_PATH", "")
                env["LD_LIBRARY_PATH"] = str(lib_dir) + (os.pathsep + old if old else "")
    elif engine == "multiwfn":
        env.setdefault("OMP_STACKSIZE", "2000M")
        env.setdefault("KMP_STACKSIZE", "2000M")

    seen = set()
    prefix: List[str] = []
    for d in extra_dirs:
        try:
            key = os.path.normcase(os.path.abspath(d))
        except OSError:
            key = d
        if key in seen:
            continue
        if Path(d).is_dir():
            seen.add(key)
            prefix.append(d)

    old_path = env.get("PATH", "")
    env["PATH"] = os.pathsep.join(prefix + ([old_path] if old_path else []))
    return env


# ---------------------------------------------------------------------------
# Solvent presets (label, MOPAC/COSMO EPS, ORCA SMD solvent name)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class SolventPreset:
    name: str
    eps: float
    smd: str
    aliases: Tuple[str, ...] = ()


SOLVENT_PRESETS: List[SolventPreset] = [
    SolventPreset("water", 78.4, "WATER", ("water", "h2o")),
    SolventPreset("octanol", 9.86, "1-OCTANOL", ("octanol", "1-octanol", "1_octanol", "1octanol")),
    SolventPreset("hexane", 1.89, "N-HEXANE", ("hexane", "n-hexane", "n_hexane", "nhexane")),
    SolventPreset("cyclohexane", 2.02, "CYCLOHEXANE", ("cyclohexane",)),
    SolventPreset("toluene", 2.38, "TOLUENE", ("toluene",)),
    SolventPreset("benzene", 2.27, "BENZENE", ("benzene",)),
    SolventPreset("chloroform", 4.81, "CHLOROFORM", ("chloroform", "chcl3")),
    SolventPreset(
        "dichloromethane", 9.08, "DICHLOROMETHANE", ("dichloromethane", "dcm", "ch2cl2")
    ),
    SolventPreset("thf", 7.58, "TETRAHYDROFURAN", ("thf", "tetrahydrofuran")),
    SolventPreset(
        "diethyl_ether", 4.24, "DIETHYL ETHER", ("diethyl_ether", "diethylether", "ether")
    ),
    SolventPreset(
        "ethyl_acetate", 6.02, "ETHYL ACETATE", ("ethyl_acetate", "ethylacetate", "etoac")
    ),
    SolventPreset("acetone", 20.7, "ACETONE", ("acetone",)),
    SolventPreset(
        "acetonitrile", 36.6, "ACETONITRILE", ("acetonitrile", "mecn", "ch3cn")
    ),
    SolventPreset("methanol", 32.7, "METHANOL", ("methanol", "meoh")),
    SolventPreset("ethanol", 24.55, "ETHANOL", ("ethanol", "etoh")),
    SolventPreset(
        "propanol", 20.1, "1-PROPANOL", ("propanol", "1-propanol", "1_propanol", "n-propanol")
    ),
    SolventPreset(
        "isopropanol", 19.9, "2-PROPANOL", ("isopropanol", "2-propanol", "2_propanol", "ipa")
    ),
    SolventPreset(
        "butanol", 17.5, "1-BUTANOL", ("butanol", "1-butanol", "1_butanol", "n-butanol")
    ),
    SolventPreset("dmso", 46.7, "DIMETHYLSULFOXIDE", ("dmso", "dimethylsulfoxide")),
    SolventPreset(
        "dmf", 37.2, "N,N-DIMETHYLFORMAMIDE", ("dmf", "dimethylformamide")
    ),
    SolventPreset(
        "carbon_tetrachloride",
        2.24,
        "CARBON TETRACHLORIDE",
        ("carbon_tetrachloride", "ccl4", "carbon tetrachloride"),
    ),
    SolventPreset("chlorobenzene", 5.62, "CHLOROBENZENE", ("chlorobenzene",)),
    SolventPreset("anisole", 4.33, "ANISOLE", ("anisole",)),
    SolventPreset("pyridine", 12.9, "PYRIDINE", ("pyridine",)),
    SolventPreset("nitromethane", 35.9, "NITROMETHANE", ("nitromethane", "meno2")),
    SolventPreset("dioxane", 2.21, "1,4-DIOXANE", ("dioxane", "1,4-dioxane", "1_4_dioxane")),
]

_REGISTRY: Dict[str, SolventPreset] = {}
for _preset in SOLVENT_PRESETS:
    for _alias in (_preset.name,) + _preset.aliases:
        _REGISTRY[_alias.lower()] = _preset


@dataclass(frozen=True)
class SolventConfig:
    label: str          # canonical label, e.g. "octanol"
    display: str        # column suffix, e.g. "Octanol"
    eps: float          # dielectric constant used for MOPAC COSMO (EPS=...)
    smd: str            # ORCA SMD solvent name, e.g. "1-OCTANOL"

    def spec(self) -> str:
        return f"{self.label}:{self.eps:g}:{self.smd}"


def display_name(label: str) -> str:
    """Convert a solvent label into a CamelCase column suffix."""
    parts = [p for p in re.split(r"[^A-Za-z0-9]+", str(label)) if p]
    if not parts:
        raise ConfigError(
            f"invalid solvent name {label!r}: use letters/digits (e.g. 'octanol' or 'my_solvent')"
        )
    return "".join(p[:1].upper() + p[1:] for p in parts)


def parse_solvent_spec(spec: str, role: str = "solvent") -> SolventConfig:
    """Parse a solvent spec: PRESET, PRESET:EPS, or NAME:EPS:ORCA_SMD_NAME."""
    raw = str(spec).strip().strip('"')
    if not raw:
        raise ConfigError(f"empty solvent specification for --{role}")
    parts = raw.split(":", 2)
    name_part = parts[0].strip()
    if not name_part:
        raise ConfigError(f"invalid solvent specification {spec!r} for --{role}")
    preset = _REGISTRY.get(name_part.lower())

    if len(parts) == 1:
        if preset is None:
            known = ", ".join(p.name for p in SOLVENT_PRESETS)
            raise ConfigError(
                f"unknown solvent preset {name_part!r} for --{role}. Known presets: {known}. "
                "For a custom solvent use the form name:EPS:ORCA_SMD_NAME "
                "(e.g. octanol:9.86:1-OCTANOL)."
            )
        label = preset.name
        return SolventConfig(label, display_name(label), float(preset.eps), preset.smd)

    eps_text = parts[1].strip()
    try:
        eps = float(eps_text)
    except ValueError as exc:
        raise ConfigError(
            f"invalid dielectric constant {eps_text!r} in --{role} {spec!r} (expected a number)"
        ) from exc
    if not math.isfinite(eps) or eps <= 0:
        raise ConfigError(f"dielectric constant must be > 0 in --{role} {spec!r}, got {eps_text!r}")

    label = preset.name if preset is not None else name_part
    display = display_name(label)

    if len(parts) == 2:
        if preset is None:
            raise ConfigError(
                f"custom solvent {name_part!r} needs an ORCA SMD solvent name: "
                f"use --{role} {name_part}:{eps_text}:ORCA_SMD_NAME (e.g. octanol:9.86:1-OCTANOL)"
            )
        smd = preset.smd
    else:
        smd = parts[2].strip().strip('"').strip("'")
        if not smd:
            raise ConfigError(
                f"missing ORCA SMD solvent name in --{role} {spec!r}; "
                "use name:EPS:ORCA_SMD_NAME"
            )
    return SolventConfig(label=label, display=display, eps=float(eps), smd=smd)


def parse_solvent_pair(polar_spec: str, nonpolar_spec: str) -> Tuple[SolventConfig, SolventConfig]:
    polar = parse_solvent_spec(polar_spec, role="polar")
    nonpolar = parse_solvent_spec(nonpolar_spec, role="nonpolar")
    if polar.display == nonpolar.display:
        raise ConfigError(
            f"--polar and --nonpolar must have different solvent names (both are {polar.label!r}); "
            "use distinct names so the CSV columns do not collide."
        )
    return polar, nonpolar


def format_solvent_table() -> str:
    lines = [f"{'preset':22s} {'EPS':>8s}  {'ORCA SMD name':<26s} aliases"]
    for p in SOLVENT_PRESETS:
        aliases = ", ".join(a for a in p.aliases if a != p.name)
        lines.append(f"{p.name:22s} {p.eps:8.2f}  {p.smd:<26s} {aliases}")
    return "\n".join(lines)
