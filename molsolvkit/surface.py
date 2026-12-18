"""Multiwfn quantitative molecular-surface analysis (via orca_2mkl -> molden)."""

from __future__ import annotations

import re
import shutil
from pathlib import Path
from typing import Any, Dict, List, Optional

from .config import build_run_env
from .qm_descriptors import SURFACE_VALUE_KEYS
from .runner import (
    EngineError,
    ParseError,
    clean_error,
    exe_command,
    last_nonempty_line,
    prepare_job_dir,
    read_text,
    run_command,
    tail_text,
)

# Menu sequence captured from interactive Multiwfn sessions (see reference
# workflow): quantitative surface analysis -> electron density isosurface
# 0.001 a.u. -> ESP mapped -> grid spacing 0.20 Bohr -> run -> leave.
MULTIWFN_SURFACE_ISOVALUE = "0.001"
MULTIWFN_SURFACE_GRID = "0.20"
MULTIWFN_SURFACE_RESPONSES: List[str] = [
    "12",               # Quantitative analysis of molecular surface
    "1",                # Select the way to define surface
    "1",                # Electron density
    MULTIWFN_SURFACE_ISOVALUE,
    "2",                # Select mapped function
    "1",                # Electrostatic potential (ESP)
    "3",                # Spacing of grid points
    MULTIWFN_SURFACE_GRID,
    "0",                # Start analysis now!
    "-1",               # Return to upper level menu (surface menu)
    "-1",               # Return to main menu
    "q",                # Exit gracefully
]

MULTIWFN_RESPONSE_TEXT = "\n".join(MULTIWFN_SURFACE_RESPONSES) + "\n"

# Regular expressions taken from the reference parse_surface.py, restricted to
# the 14 surface descriptors requested.  Where Multiwfn prints a value twice
# (a.u. then kcal/mol, or Bohr then Angstrom), the second, more interpretable
# value is captured.
_SURFACE_PATTERNS: Dict[str, str] = {
    "MPI": r"(?m)^\s*Molecular polarity index \(MPI\):[^\n]*?\(\s*([-\d.Ee+]+)",
    "ESP_min": r"(?m)^\s*Minimal value:\s*([-\d.Ee+]+)",
    "ESP_max": r"Maximal value:\s*([-\d.Ee+]+)",
    "ESP_avg": r"(?m)^\s*Overall average value:[^\n]*?\(\s*([-\d.Ee+]+)",
    "ESP_avg_neg": r"(?m)^\s*Negative average value:[^\n]*?\(\s*([-\d.Ee+]+)",
    "sigma2_pos": r"(?m)^\s*Positive variance:[^\n]*?\(\s*([-\d.Ee+]+)",
    "sigma2_neg": r"(?m)^\s*Negative variance:[^\n]*?\(\s*([-\d.Ee+]+)",
    "nu": r"(?m)^\s*Balance of charges \(nu\):\s*([-\d.Ee+]+)",
    "skew_overall": r"(?m)^\s*Overall skewness:\s*([-\d.Ee+]+)",
    "SA_nonpolar": r"(?m)^\s*Nonpolar surface area[^:]*:\s*([-\d.Ee+]+)",
    "SA_polar": r"(?m)^\s*Polar surface area[^:]*:\s*([-\d.Ee+]+)",
    "Sphericity": r"(?m)^\s*Sphericity:\s*([-\d.Ee+]+)",
    "Volume_Bohr3": r"(?m)^\s*Volume:\s*([-\d.Ee+]+)\s*Bohr",
    "Density": r"(?m)^\s*Estimated density[^:]*:\s*([-\d.Ee+]+)",
}
assert list(_SURFACE_PATTERNS.keys()) == SURFACE_VALUE_KEYS


def parse_multiwfn_surface(text: str) -> Dict[str, float]:
    """Extract the 14 requested descriptors from Multiwfn surface output."""
    if "Surface analysis finished" not in text:
        raise ParseError("Multiwfn output does not contain 'Surface analysis finished'")

    i = text.rfind("Summary of surface analysis")
    body = text[i:] if i >= 0 else text
    head = text[:i] if i >= 0 else ""

    out: Dict[str, float] = {}
    missing: List[str] = []
    for key in SURFACE_VALUE_KEYS:
        pat = _SURFACE_PATTERNS[key]
        m = re.search(pat, body, re.IGNORECASE | re.DOTALL)
        if m is None:
            m = re.search(pat, head, re.IGNORECASE | re.DOTALL)
        if m is None:
            missing.append(key)
            continue
        try:
            out[key] = float(m.group(1))
        except (TypeError, ValueError):
            missing.append(key)
    if missing:
        raise ParseError("surface descriptors missing from Multiwfn output: " + ", ".join(missing))
    return out


def run_surface(
    multiwfn_exe: str,
    orca_2mkl_exe: str,
    gbw_path: Path,
    job_dir: Path,
    threads: int = 1,
    timeout: float = 0.0,
) -> Dict[str, Any]:
    """Convert an ORCA .gbw to Molden (orca_2mkl) and run Multiwfn surface analysis.

    Returns {"values": {14 descriptors}, "elapsed_s": float, "output_file": str}.
    The (potentially large) scratch directory with the copied .gbw and Molden
    file is deleted afterwards; ``multiwfn.out`` and ``multiwfn.err`` are kept
    in ``job_dir``.
    """
    job_dir = prepare_job_dir(job_dir)
    gbw_path = Path(gbw_path)
    if not gbw_path.is_file():
        raise EngineError(f"ORCA wavefunction file not found: '{gbw_path}'")

    scratch = job_dir / "scratch"
    scratch.mkdir(parents=True, exist_ok=True)
    response_file = job_dir / "multiwfn_commands.txt"
    response_file.write_text(MULTIWFN_RESPONSE_TEXT, encoding="utf-8")

    try:
        # --- 1. orca_2mkl job -molden (in scratch, with a local copy of job.gbw)
        try:
            shutil.copy2(gbw_path, scratch / "job.gbw")
        except OSError as exc:
            raise EngineError(f"could not copy ORCA .gbw into scratch: {exc}") from exc

        env_o2m = build_run_env(orca_2mkl_exe, "orca_2mkl")
        rc, elapsed_o2m, timed_out = run_command(
            exe_command(orca_2mkl_exe, ["job", "-molden"]),
            cwd=scratch,
            env=env_o2m,
            timeout=timeout,
            stdout_name="orca_2mkl.stdout.log",
            stderr_name="orca_2mkl.stderr.log",
        )
        if timed_out:
            raise EngineError(f"orca_2mkl timed out after {timeout:g} s")
        molden = scratch / "job.molden.input"
        if rc != 0 or not molden.is_file():
            hint = (
                tail_text(scratch / "orca_2mkl.stderr.log")
                or tail_text(scratch / "orca_2mkl.stdout.log")
                or "no job.molden.input produced"
            )
            raise EngineError(
                clean_error(f"orca_2mkl failed (exit code {rc}): {hint}", 400)
            )

        # --- 2. Multiwfn surface analysis (stdout -> multiwfn.out)
        env_mw = build_run_env(multiwfn_exe, "multiwfn")
        out_name = "multiwfn.out"
        err_name = "multiwfn.err"
        rc, elapsed_mw, timed_out = run_command(
            exe_command(multiwfn_exe, ["job.molden.input", "-nt", str(max(1, int(threads)))]),
            cwd=scratch,
            env=env_mw,
            timeout=timeout,
            stdout_name=out_name,
            stderr_name=err_name,
            stdin_path=response_file,
        )
        mw_text = read_text(scratch / out_name)
        # Keep the Multiwfn output/error logs in the persistent job directory.
        for name in (out_name, err_name):
            src = scratch / name
            if src.is_file():
                try:
                    shutil.copy2(src, job_dir / name)
                except OSError:
                    pass

        if timed_out:
            raise EngineError(f"Multiwfn timed out after {timeout:g} s")
        if rc != 0:
            hint = last_nonempty_line(mw_text) or tail_text(scratch / err_name)
            raise EngineError(
                clean_error(f"Multiwfn exited with code {rc}" + (f": {hint}" if hint else ""), 400)
            )
        try:
            values = parse_multiwfn_surface(mw_text)
        except ParseError as exc:
            hint = last_nonempty_line(mw_text)
            raise EngineError(
                clean_error(
                    f"Multiwfn surface analysis failed: {exc}" + (f" ({hint})" if hint else ""),
                    400,
                )
            ) from exc

        return {
            "values": values,
            "elapsed_s": elapsed_o2m + elapsed_mw,
            "output_file": str(job_dir / out_name),
        }
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
