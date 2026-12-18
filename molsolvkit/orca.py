"""ORCA SMD single-point input generation, execution and output parsing."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .config import build_run_env
from .runner import (
    EngineError,
    ParseError,
    clean_error,
    exe_command,
    failure_hint,
    last_nonempty_line,
    prepare_job_dir,
    read_text,
    run_command,
    tail_text,
)

_F = r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?"

# Common method labels (as accepted by --qm-method) mapped to ORCA keywords.
ORCA_METHOD_MAP = {
    "b3lyp": "B3LYP",
    "b3lyp-d3": "B3LYP D3",
    "b3lyp-d3bj": "B3LYP D3BJ",
    "b3lyp-d4": "B3LYP D4",
    "pbe0": "PBE0",
    "pbe0-d3bj": "PBE0 D3BJ",
    "pbe": "PBE",
    "pbe-d3bj": "PBE D3BJ",
    "bp86": "BP86",
    "bp86-d3bj": "BP86 D3BJ",
    "tpss": "TPSS",
    "tpssh": "TPSSH",
    "wb97x-d": "wB97X-D",
    "wb97x-d3": "wB97X-D3",
    "wb97x-v": "wB97X-V",
    "m06-2x": "M062X",
    "hf": "HF",
    "mp2": "MP2",
}

_ORCA_ROW_RE = re.compile(
    r"^\s*(\d+)\s+([0-9]*\.?[0-9]+)\s+(-?\d+\.\d+(?:[EeDd][-+]?\d+)?)\s+(-?\d+\.\d+(?:[EeDd][-+]?\d+)?)"
)

_ORCA_HINT_MARKERS = (
    "error",
    "aborting",
    "did not converge",
    "not converged",
    "scf not converged",
    "failure",
    "failed",
    "could not",
    "unable",
    "error termination",
    "terminated abnormally",
)


def normalize_orca_method(method: str) -> str:
    """Convert a method label to ORCA keywords, e.g. 'b3lyp-d3bj' -> 'B3LYP D3BJ'."""
    text = " ".join(str(method).strip().split())
    if not text:
        raise ValueError("empty QM method")
    key = "-".join(text.lower().split())
    if key in ORCA_METHOD_MAP:
        return ORCA_METHOD_MAP[key]
    if " " in text:
        # Assume the user supplied ORCA keywords directly (e.g. "B3LYP D3BJ RIJCOSX").
        return text
    return text.upper()


def _clean_smd_name(smd_solvent: str) -> str:
    name = str(smd_solvent).replace('"', "").replace("\n", " ").strip()
    if not name:
        raise ValueError("empty ORCA SMD solvent name")
    return name


def write_orca_input(
    path: Path,
    symbols: Sequence[str],
    coords: Sequence[Sequence[float]],
    charge: int,
    multiplicity: int,
    method: str,
    basis: str,
    smd_solvent: str,
    threads: int = 1,
    memory_mb_per_core: int = 1000,
    extra: str = "",
) -> None:
    """Write an ORCA SMD single-point input file.

    ``extra`` behaves as follows:
      * single-line keywords (e.g. "CHELPG", "RIJCOSX def2/J") are appended to
        the ``!`` route line;
      * multi-line text or text starting with ``%`` is inserted verbatim after
        the ``%cpcm`` block (before the coordinates), e.g. for a ``%scf`` block.
    """
    method_keywords = normalize_orca_method(method)
    basis_text = " ".join(str(basis).strip().split())
    if not basis_text:
        raise ValueError("empty QM basis")
    route = f"! {method_keywords} {basis_text} TightSCF"

    lines: List[str] = []
    extra_text = str(extra or "").strip()
    if extra_text and "\n" not in extra_text and not extra_text.lstrip().startswith("%"):
        route += " " + " ".join(extra_text.split())
        extra_text = ""
    lines.append(route)

    if int(threads) > 1:
        lines.append(f"%pal nprocs {int(threads)} end")
    lines.append(f"%maxcore {max(256, int(memory_mb_per_core))}")
    lines.append("%cpcm")
    lines.append("  smd true")
    lines.append(f'  SMDSOLVENT "{_clean_smd_name(smd_solvent)}"')
    lines.append("end")
    if extra_text:
        lines.extend(extra_text.splitlines())
    lines.append(f"* xyz {int(charge)} {int(multiplicity)}")
    for sym, (x, y, z) in zip(symbols, coords):
        lines.append(f"{sym:<2s} {x: .10f} {y: .10f} {z: .10f}")
    lines.append("*")
    lines.append("")
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def _parse_total_energy(text: str) -> Optional[float]:
    """ORCA 'Total Energy' in the TOTAL SCF ENERGY block (after SMD CDS)."""
    patterns = [
        r"^Total Energy\s*:\s*(" + _F + r")\s+Eh",
        r"Total Energy after SMD CDS correction\s*=\s*(" + _F + r")\s+Eh",
        r"FINAL\s+SINGLE\s+POINT\s+ENERGY\s+(" + _F + r")",
    ]
    for pat in patterns:
        matches = re.findall(pat, text, flags=re.MULTILINE | re.IGNORECASE)
        if matches:
            return float(matches[-1].replace("D", "E").replace("d", "e"))
    return None


def _parse_orbitals_ha(text: str) -> Optional[Tuple[float, float]]:
    """HOMO/LUMO in Hartree from the last ORBITAL ENERGIES block.

    For open-shell jobs the alpha (SPIN UP) orbitals are used, matching the
    convention in the reference extraction scripts.
    """
    lines = text.replace("\r\n", "\n").replace("\r", "\n").splitlines()
    start: Optional[int] = None
    for i, ln in enumerate(lines):
        if ln.strip().upper() == "ORBITAL ENERGIES":
            start = i
    if start is None:
        return None

    spin = "alpha"
    rows: Dict[str, List[Tuple[int, float, float]]] = {"alpha": [], "beta": []}
    started = False
    for ln in lines[start + 1 :]:
        s = ln.strip()
        if not s:
            continue
        up = s.upper()
        if "SPIN UP ORBITALS" in up:
            spin = "alpha"
            continue
        if "SPIN DOWN ORBITALS" in up:
            spin = "beta"
            continue
        if up.startswith("NO ") and "OCC" in up:
            continue
        if set(s) <= set("-=_"):
            continue
        m = _ORCA_ROW_RE.match(ln)
        if m:
            idx = int(m.group(1))
            occ = float(m.group(2))
            energy = float(m.group(3).replace("D", "E").replace("d", "e"))
            rows[spin].append((idx, occ, energy))
            started = True
            continue
        if started:
            break

    def _frontier(block: Sequence[Tuple[int, float, float]]) -> Optional[Tuple[float, float]]:
        if not block:
            return None
        occ = [r for r in block if r[1] > 0.5]
        vir = [r for r in block if r[1] <= 0.5]
        if not occ or not vir:
            return None
        homo_idx, _, homo = max(occ, key=lambda r: r[0])
        above = [v for v in vir if v[0] > homo_idx]
        if above:
            lumo = min(above, key=lambda r: r[0])[2]
        else:
            lumo = min(v[2] for v in vir)
        return homo, lumo

    result = _frontier(rows["alpha"])
    if result is None:
        result = _frontier(rows["beta"])
    return result


def _parse_dipole_au(text: str) -> Optional[float]:
    matches = re.findall(
        r"Magnitude\s*\(a\.u\.\)\s*:\s*(" + _F + r")", text, flags=re.IGNORECASE
    )
    if not matches:
        return None
    return float(matches[-1].replace("D", "E").replace("d", "e"))


def _parse_smd_cds(text: str) -> Optional[float]:
    matches = re.findall(
        r"SMD\s+CDS\s+free\s+energy\s+correction\s+energy\s*:\s*(" + _F + r")",
        text,
        flags=re.IGNORECASE,
    )
    if not matches:
        return None
    return float(matches[-1].replace("D", "E").replace("d", "e"))


def _parse_virial_ratio(text: str) -> Optional[float]:
    matches = re.findall(
        r"^Virial Ratio\s*:\s*(" + _F + r")", text, flags=re.MULTILINE | re.IGNORECASE
    )
    if not matches:
        return None
    return float(matches[-1].replace("D", "E").replace("d", "e"))


def parse_orca_smd_output(text: str) -> Dict[str, Any]:
    """Parse an ORCA SMD single-point output (Hartree / a.u. / kcal/mol)."""
    text = text.replace("\r\n", "\n").replace("\r", "\n")

    total = _parse_total_energy(text)
    if total is None:
        raise ParseError("SCF energy ('Total Energy') not found in ORCA output")

    frontier = _parse_orbitals_ha(text)
    if frontier is None:
        raise ParseError("occupied/virtual orbital energies not found in ORCA output")
    homo, lumo = frontier

    cds = _parse_smd_cds(text)
    if cds is None:
        raise ParseError(
            "SMD CDS free energy correction energy not found in ORCA output "
            "(was the SMD solvation model enabled?)"
        )

    values: Dict[str, Any] = {
        "E_Ha": total,
        "HOMO_Ha": homo,
        "LUMO_Ha": lumo,
        "Dipole_au": _parse_dipole_au(text),
        "SMD_CDS_kcal_mol": cds,
        "VirialRatio": _parse_virial_ratio(text),
    }
    return values


def _orca_hint(text: str) -> str:
    return failure_hint(text, _ORCA_HINT_MARKERS)


def run_orca(
    exe: str,
    job_dir: Path,
    symbols: Sequence[str],
    coords: Sequence[Sequence[float]],
    meta: Dict[str, Any],
    method: str = "b3lyp",
    basis: str = "def2-TZVP",
    smd_solvent: str = "WATER",
    threads: int = 1,
    memory_mb_per_core: int = 1000,
    extra: str = "",
    timeout: float = 0.0,
) -> Dict[str, Any]:
    """Run one ORCA SMD single-point job and return parsed values."""
    job_dir = prepare_job_dir(job_dir)

    write_orca_input(
        job_dir / "job.inp",
        symbols,
        coords,
        charge=int(meta["charge"]),
        multiplicity=int(meta["multiplicity"]),
        method=method,
        basis=basis,
        smd_solvent=smd_solvent,
        threads=threads,
        memory_mb_per_core=memory_mb_per_core,
        extra=extra,
    )

    env = build_run_env(exe, "orca")
    # ORCA writes its main output to stdout (the usual invocation is
    # `orca job.inp > job.out`), so capture stdout as job.out and stderr as job.err.
    rc, elapsed, timed_out = run_command(
        exe_command(exe, ["job.inp"]),
        cwd=job_dir,
        env=env,
        timeout=timeout,
        stdout_name="job.out",
        stderr_name="job.err",
    )

    if timed_out:
        raise EngineError(f"ORCA timed out after {timeout:g} s")

    text = read_text(job_dir / "job.out")
    err_text = read_text(job_dir / "job.err")
    if rc != 0:
        hint = (
            _orca_hint(text)
            or _orca_hint(err_text)
            or tail_text(job_dir / "job.err")
            or tail_text(job_dir / "job.out")
        )
        raise EngineError(clean_error(f"ORCA exited with code {rc}" + (f": {hint}" if hint else ""), 400))

    if not text.strip():
        hint = _orca_hint(err_text) or tail_text(job_dir / "job.err")
        raise EngineError(
            clean_error("ORCA produced no output in job.out" + (f": {hint}" if hint else ""), 400)
        )

    try:
        values = parse_orca_smd_output(text)
    except ParseError as exc:
        hint = _orca_hint(text) or last_nonempty_line(text)
        raise EngineError(
            clean_error(f"ORCA output could not be parsed: {exc}" + (f" ({hint})" if hint else ""), 400)
        ) from exc

    return {"values": values, "elapsed_s": elapsed}
