"""MOPAC (PM7/PM6, COSMO via EPS=...) input generation, execution and parsing."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from .config import build_run_env
from .runner import (
    EngineError,
    ParseError,
    clean_error,
    failure_hint,
    exe_command,
    last_nonempty_line,
    prepare_job_dir,
    read_text,
    run_command,
    tail_text,
)

MOPAC_METHODS = [
    "AM1",
    "PM3",
    "PM6",
    "PM6-D3",
    "PM6-D3H4",
    "PM6-D3H4X",
    "PM6-DH2",
    "PM7",
    "PM7-TS",
    "RM1",
    "MNDO",
    "MNDOD",
]

_F = r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?"
# RHF:   HOMO LUMO ENERGIES (EV) = HOMO LUMO
# UHF:   ALPHA SOMO LUMO (EV)    = SOMO LUMO
#        BETA  SOMO LUMO (EV)    = SOMO LUMO
_FRONTIER_RE = re.compile(
    r"(?:(ALPHA|BETA)\s+)?(?:HOMO|SOMO)\s+LUMO(?:\s+ENERGIES)?\s*\(\s*EV\s*\)\s*=\s*("
    + _F
    + r")\s+("
    + _F
    + r")",
    re.IGNORECASE,
)
_FILLED_RE = re.compile(r"NO\.?\s+OF\s+FILLED\s+LEVELS\s*=\s*(\d+)", re.IGNORECASE)
_HEAT_RE = re.compile(
    r"(?:FINAL\s+)?HEAT\s+OF\s+FORMATION\s*=\s*(" + _F + r")\s*KCAL/MOL", re.IGNORECASE
)
_TOTAL_RE = re.compile(r"TOTAL\s+ENERGY\s*=\s*(" + _F + r")\s*EV", re.IGNORECASE)
_DIPOLE_RE = re.compile(r"DIPOLE\s*=\s*(" + _F + r")\s*DEBYE", re.IGNORECASE)

_HINT_MARKERS = (
    "error",
    "failed",
    "not achieved",
    "not converge",
    "did not converge",
    "unable",
    "abort",
    "fatal",
    "invalid keyword",
    "unknown keyword",
    "unrecognised",
    "unrecognized",
)


def _to_float(token: str) -> float:
    return float(token.replace("D", "E").replace("d", "e"))


def write_mopac_input(
    path: Path,
    symbols: Sequence[str],
    coords: Sequence[Sequence[float]],
    method: str,
    charge: int,
    multiplicity: int,
    eps: float,
    task: str = "opt",
    threads: int = 1,
    extra_keywords: str = "",
    title: str = "molsolvkit",
) -> None:
    """Write a MOPAC .mop input file with COSMO solvation (EPS=...).

    Coordinates are Cartesian in Angstrom (XYZ keyword).  ``extra_keywords``
    typically holds optimizer settings such as ``EF GNORM=1.0``.
    """
    keywords: List[str] = [
        method.strip().upper(),
        f"EPS={float(eps):g}",
        "XYZ",
        f"CHARGE={int(charge)}",
        f"MS={(int(multiplicity) - 1) / 2:g}",
        f"THREADS={max(1, int(threads))}",
    ]
    if int(multiplicity) > 1:
        # MOPAC needs UHF explicitly for even-electron open-shell species
        # (e.g. triplets); it is also valid for doublets.
        keywords.append("UHF")
    if task == "sp":
        keywords.append("1SCF")
    extra = " ".join(str(extra_keywords or "").split())
    if extra:
        keywords.append(extra)

    lines = [" ".join(keywords), str(title).replace("\n", " "), ""]
    for sym, (x, y, z) in zip(symbols, coords):
        lines.append(f"{sym:<2s} {x: .8f} {y: .8f} {z: .8f}")
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def _parse_eigenvalue_fallback(text: str) -> Optional[tuple]:
    """Fallback: read the plain EIGENVALUES block + NO. OF FILLED LEVELS."""
    lines = text.splitlines()
    blocks: List[List[float]] = []
    for i, ln in enumerate(lines):
        if not re.match(r"^\s*EIGENVALUES\s*$", ln, flags=re.IGNORECASE):
            continue
        vals: List[float] = []
        j = i + 1
        while j < len(lines):
            s = lines[j].strip()
            if not s:
                if vals:
                    break
                j += 1
                continue
            nums = re.findall(_F, s)
            leftover = re.sub(_F, "", s).strip()
            if nums and not leftover:
                vals.extend(_to_float(x) for x in nums)
                j += 1
            else:
                break
        if vals:
            blocks.append(vals)
    if not blocks:
        return None
    filled_matches = _FILLED_RE.findall(text)
    if not filled_matches:
        return None
    filled = int(filled_matches[-1])
    eigs = blocks[-1]
    if filled < 1 or filled >= len(eigs):
        return None
    return eigs[filled - 1], eigs[filled]


def _parse_dipole(text: str) -> Optional[float]:
    matches = _DIPOLE_RE.findall(text)
    if matches:
        return _to_float(matches[-1])
    lines = text.splitlines()
    dipole: Optional[float] = None
    for i, ln in enumerate(lines):
        if re.match(r"^\s*DIPOLE\s+X\s+Y\s+Z\s+TOTAL\s*$", ln):
            for j in range(i + 1, min(i + 12, len(lines))):
                m = re.match(r"^\s*SUM\s+(.*)$", lines[j])
                if m:
                    nums = re.findall(_F, m.group(1))
                    if nums:
                        dipole = _to_float(nums[-1])
                    break
    return dipole


def parse_mopac_output(text: str) -> Dict[str, Any]:
    """Parse frontier energies (eV), heat of formation, total energy and dipole."""
    text = text.replace("\r\n", "\n").replace("\r", "\n")

    plain_hl = None
    alpha_hl = None
    beta_hl = None
    for spin, h_s, l_s in _FRONTIER_RE.findall(text):
        pair = (_to_float(h_s), _to_float(l_s))
        key = spin.upper()
        if key == "ALPHA":
            alpha_hl = pair
        elif key == "BETA":
            beta_hl = pair
        else:
            plain_hl = pair

    primary = alpha_hl or plain_hl or beta_hl
    if primary is None:
        primary = _parse_eigenvalue_fallback(text)
    if primary is None:
        raise ParseError("HOMO/LUMO (or SOMO/LUMO) energies not found in MOPAC output")
    homo, lumo = primary

    values: Dict[str, Any] = {"homo_eV": homo, "lumo_eV": lumo}
    if beta_hl is not None:
        values["homo_beta_eV"], values["lumo_beta_eV"] = beta_hl
    heat = _HEAT_RE.findall(text)
    values["heat_of_formation_kcal_mol"] = _to_float(heat[-1]) if heat else None
    total = _TOTAL_RE.findall(text)
    values["total_energy_eV"] = _to_float(total[-1]) if total else None
    values["dipole_D"] = _parse_dipole(text)
    return values


def _parse_geometry_block(
    lines: Sequence[str], expected_symbols: Optional[Sequence[str]] = None
) -> Optional[Dict[str, Any]]:
    """Parse atom rows following a geometry header.

    Handles both MOPAC coordinate styles and tolerates blank lines between rows:
      * "CARTESIAN COORDINATES":  1 O 0.0000 0.0000 0.0000  (optionally with '*')
      * "FINAL GEOMETRY OBTAINED":  O 0.00000000 +1 0.00000000 +1 0.00000000 +1
    """
    symbols: List[str] = []
    coords: List[List[float]] = []
    started = False
    for ln in lines:
        s = ln.strip()
        if not s:
            # MOPAC inserts blank lines between atom rows in some output styles;
            # the block only ends at the first non-atom text line after rows.
            continue
        tokens = s.replace("*", " ").split()
        sym: Optional[str] = None
        rest: List[str] = []
        if len(tokens) >= 5 and tokens[0].isdigit() and re.fullmatch(r"[A-Za-z]{1,2}", tokens[1]):
            sym, rest = tokens[1], tokens[2:]
        elif len(tokens) >= 4 and re.fullmatch(r"[A-Za-z]{1,2}", tokens[0]):
            sym, rest = tokens[0], tokens[1:]

        if sym is not None:
            # Take the first three real-valued tokens; ignore integer
            # optimisation flags (+1 / 0) and any trailing charge column.
            values: List[str] = []
            for tok in rest:
                if not re.fullmatch(_F, tok):
                    break
                if re.fullmatch(r"[+-]?\d+", tok):
                    continue
                values.append(tok)
                if len(values) == 3:
                    break
            if len(values) == 3:
                try:
                    x, y, z = (_to_float(v) for v in values)
                except ValueError:
                    if started:
                        break
                    continue
                symbols.append(sym.capitalize())
                coords.append([x, y, z])
                started = True
                continue
        if started:
            break

    if not symbols:
        return None
    if expected_symbols is not None:
        expected = [s.capitalize() for s in expected_symbols]
        if len(expected) != len(symbols) or expected != symbols:
            return None
    return {"symbols": symbols, "coords": coords}


def parse_mopac_geometry(
    text: str, expected_symbols: Optional[Sequence[str]] = None
) -> Optional[Dict[str, Any]]:
    """Extract the final geometry from MOPAC .out or .arc text."""
    lines = text.replace("\r\n", "\n").replace("\r", "\n").splitlines()
    starts = [
        i
        for i, ln in enumerate(lines)
        if "CARTESIAN COORDINATES" in ln.upper() or "FINAL GEOMETRY OBTAINED" in ln.upper()
    ]
    # The last matching block is the final geometry; fall back to earlier blocks
    # if the last one is truncated or does not match the expected atom list.
    for start in reversed(starts):
        geom = _parse_geometry_block(lines[start + 1 :], expected_symbols)
        if geom is not None:
            return geom
    return None


def _mopac_hint(text: str) -> str:
    return failure_hint(text, _HINT_MARKERS)


def run_mopac(
    exe: str,
    job_dir: Path,
    symbols: Sequence[str],
    coords: Sequence[Sequence[float]],
    meta: Dict[str, Any],
    method: str = "PM7",
    eps: float = 78.4,
    task: str = "opt",
    threads: int = 1,
    extra_keywords: str = "",
    timeout: float = 0.0,
) -> Dict[str, Any]:
    """Run one MOPAC COSMO job.

    Returns {"geometry": {"symbols": [...], "coords": [[x,y,z], ...]},
             "values": {...}, "elapsed_s": float}.

    For ``task == "opt"`` the final optimized geometry is required.  For
    ``task == "sp"`` the input geometry is returned if no geometry block is
    found in the output.
    """
    job_dir = prepare_job_dir(job_dir)
    inp = job_dir / "job.mop"
    write_mopac_input(
        inp,
        symbols,
        coords,
        method=method,
        charge=int(meta["charge"]),
        multiplicity=int(meta["multiplicity"]),
        eps=float(eps),
        task=task,
        threads=threads,
        extra_keywords=extra_keywords,
        title=f"molsolvkit {meta.get('id', '')}",
    )

    env = build_run_env(exe, "mopac")
    rc, elapsed, timed_out = run_command(exe_command(exe, ["job.mop"]), cwd=job_dir, env=env, timeout=timeout)

    if timed_out:
        raise EngineError(f"MOPAC timed out after {timeout:g} s")
    if rc != 0:
        hint = (
            _mopac_hint(read_text(job_dir / "job.out"))
            or tail_text(job_dir / "stderr.log")
            or tail_text(job_dir / "stdout.log")
        )
        raise EngineError(clean_error(f"MOPAC exited with code {rc}" + (f": {hint}" if hint else ""), 400))

    out_file = job_dir / "job.out"
    text = read_text(out_file)
    if not text:
        hint = tail_text(job_dir / "stderr.log") or tail_text(job_dir / "stdout.log")
        raise EngineError(clean_error("MOPAC produced no job.out" + (f": {hint}" if hint else ""), 400))

    try:
        values = parse_mopac_output(text)
    except ParseError as exc:
        hint = _mopac_hint(text) or last_nonempty_line(text)
        raise EngineError(
            clean_error(f"MOPAC output could not be parsed: {exc}" + (f" ({hint})" if hint else ""), 400)
        ) from exc

    # The .arc file holds the full-precision "FINAL GEOMETRY OBTAINED" block;
    # fall back to the .out geometry (which may be printed with 4 decimals).
    geometry: Optional[Dict[str, Any]] = None
    arc_text = read_text(job_dir / "job.arc")
    if arc_text:
        geometry = parse_mopac_geometry(arc_text, expected_symbols=symbols)
    if geometry is None:
        geometry = parse_mopac_geometry(text, expected_symbols=symbols)

    if geometry is None:
        if task == "opt":
            raise EngineError(
                "MOPAC finished but the optimized geometry could not be extracted "
                "from job.arc/job.out"
            )
        geometry = {
            "symbols": [s.capitalize() for s in symbols],
            "coords": [[float(x), float(y), float(z)] for x, y, z in coords],
        }

    return {"geometry": geometry, "values": values, "elapsed_s": elapsed}
