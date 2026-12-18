"""Fake MOPAC / ORCA / orca_2mkl / Multiwfn executables for the test-suite.

Invoked through a tiny platform wrapper as:

    python fake_engines.py {mopac|orca|orca_2mkl|multiwfn} <engine arguments>

Environment variables (all optional):
    FAKE_ENGINE_LOG_DIR              directory; one log file per invocation
    FAKE_MOPAC_FAIL_CHARGES          comma-separated charges that make MOPAC fail
    FAKE_ORCA_FAIL_CHARGES           comma-separated charges that make ORCA fail
    FAKE_ORCA_FAIL_SOLVENTS          comma-separated SMD names that make ORCA fail
    FAKE_ORCA_BAD_OUTPUT_SOLVENTS    comma-separated SMD names that make ORCA print
                                     an incomplete output but exit 0
    FAKE_ORCA_2MKL_FAIL              "1" makes orca_2mkl fail
    FAKE_MULTIWFN_FAIL_SOLVENTS      comma-separated SMD names that make Multiwfn
                                     exit 0 without a finished surface summary
    FAKE_MULTIWFN_MISSING_FIELD      "1" omits the MPI line from the Multiwfn summary
"""

import os
import re
import sys
import time
from pathlib import Path

_FAKE = "fake molsolvkit engine"


def _log(kind: str, message: str) -> None:
    log_dir = os.environ.get("FAKE_ENGINE_LOG_DIR")
    if log_dir:
        path = Path(log_dir) / f"{kind}_{os.getpid()}_{time.time_ns()}.log"
        path.write_text(f"{kind} {message}\n", encoding="utf-8")


def _csv_set(var: str) -> set:
    return {p.strip().lower() for p in os.environ.get(var, "").split(",") if p.strip()}


def _fail_charges(var: str) -> set:
    out = set()
    for part in _csv_set(var):
        try:
            out.add(int(part))
        except ValueError:
            pass
    return out


# ---------------------------------------------------------------------------
# MOPAC
# ---------------------------------------------------------------------------


def fake_mopac(args) -> int:
    inp = Path(args[-1])
    out = inp.with_name(inp.stem + ".out")
    arc = inp.with_name(inp.stem + ".arc")
    lines = inp.read_text(encoding="utf-8").splitlines()
    keywords = lines[0].split()
    kw_line = lines[0]
    method = keywords[0]
    m_eps = re.search(r"EPS=([0-9.]+)", kw_line)
    eps = float(m_eps.group(1)) if m_eps else 0.0
    m_chg = re.search(r"CHARGE=(-?\d+)", kw_line)
    charge = int(m_chg.group(1)) if m_chg else 0
    m_ms = re.search(r"MS=([0-9.]+)", kw_line)
    total_spin = float(m_ms.group(1)) if m_ms else 0.0
    is_sp = "1SCF" in keywords
    is_uhf = "UHF" in keywords

    _log(
        "mopac",
        f"eps={eps:g} charge={charge} method={method} sp={int(is_sp)} uhf={int(is_uhf)}",
    )

    if charge in _fail_charges("FAKE_MOPAC_FAIL_CHARGES"):
        out.write_text(" SCF FIELD NOT ACHIEVED\n == MOPAC DONE ==\n", encoding="utf-8")
        print("fake mopac: SCF failed", file=sys.stderr)
        return 1

    # Shift x by EPS * 1e-4 so every solvent has a distinct optimized geometry
    # and tests can verify that ORCA receives the solvent-specific MOPAC geometry.
    shift = round(eps, 2) * 1e-4
    xyz = []
    for ln in lines[3:]:
        parts = ln.split()
        if len(parts) < 4:
            continue
        try:
            x, y, z = (float(v) for v in parts[1:4])
        except ValueError:
            continue
        xyz.append((parts[0], x + shift, y, z))

    if total_spin > 0:
        frontier_lines = [
            "          NO. OF ALPHA ELECTRONS  =          5",
            "          NO. OF BETA  ELECTRONS  =          4",
            "          IONIZATION POTENTIAL    =          8.000000 EV",
            "          ALPHA SOMO LUMO (EV)    =         -8.000 -1.000",
            "          BETA  SOMO LUMO (EV)    =         -7.900 -0.900",
        ]
    else:
        frontier_lines = [
            "          NO. OF FILLED LEVELS    =          1",
            "          IONIZATION POTENTIAL    =          8.000000 EV",
            "          HOMO LUMO ENERGIES (EV) =        -8.000 -1.000",
        ]

    out_lines = [
        " *******************************************************************************",
        f"                            {method} CALCULATION RESULTS",
        " *******************************************************************************",
        "          FINAL HEAT OF FORMATION =        -10.00000 KCAL/MOL =     -41.84 KJ/MOL",
        "          TOTAL ENERGY            =       -100.00000 EV",
        "          ELECTRONIC ENERGY       =       -200.00000 EV  POINT GROUP:       C1",
        "          DIPOLE                  =          1.50000 DEBYE    POINT GROUP:       C1",
    ] + frontier_lines + [""]

    if not is_sp:
        out_lines += ["                             CARTESIAN COORDINATES", ""]
        # Like MOPAC2012, print the final .out geometry with only 4 decimals.
        for i, (sym, x, y, z) in enumerate(xyz, start=1):
            out_lines.append(f"{i:4d}   {sym}   {x: .4f} {y: .4f} {z: .4f}")
        out_lines += ["", " == MOPAC DONE ==", ""]
    else:
        out_lines += [" == MOPAC DONE ==", ""]
    out.write_text("\n".join(out_lines), encoding="utf-8")

    if not is_sp:
        # The .arc file carries the full-precision "FINAL GEOMETRY OBTAINED" block.
        arc_lines = [
            "          FINAL GEOMETRY OBTAINED                                    CHARGE",
            kw_line,
            lines[1] if len(lines) > 1 else "fake",
            "",
        ]
        for sym, x, y, z in xyz:
            arc_lines.append(f"  {sym:<2s} {x: .8f} +1 {y: .8f} +1 {z: .8f} +1     0.0000")
        arc_lines += ["", ""]
        arc.write_text("\n".join(arc_lines), encoding="utf-8")
    return 0


# ---------------------------------------------------------------------------
# ORCA
# ---------------------------------------------------------------------------


def fake_orca(args) -> int:
    inp = Path(args[-1])
    out = inp.with_name(inp.stem + ".out")
    gbw = inp.with_name(inp.stem + ".gbw")
    text = inp.read_text(encoding="utf-8")
    lines = text.splitlines()

    route = next((ln for ln in lines if ln.lstrip().startswith("!")), "! B3LYP def2-TZVP")
    m_smd = re.search(r'SMDSOLVENT\s+"([^"]*)"', text, flags=re.IGNORECASE)
    smd = m_smd.group(1) if m_smd else ""
    m_xyz = re.search(r"\*\s*xyz\s+(-?\d+)\s+(\d+)", text)
    charge, mult = (int(m_xyz.group(1)), int(m_xyz.group(2))) if m_xyz else (0, 1)

    _log("orca", f"smd={smd} charge={charge} mult={mult} route={route.strip()}")

    fail_solvents = _csv_set("FAKE_ORCA_FAIL_SOLVENTS")
    bad_solvents = _csv_set("FAKE_ORCA_BAD_OUTPUT_SOLVENTS")
    if charge in _fail_charges("FAKE_ORCA_FAIL_CHARGES") or smd.lower() in fail_solvents:
        out.write_text(
            "aborting the run: fake ORCA failure\n"
            "ORCA finished by error termination in SCF\n",
            encoding="utf-8",
        )
        print("fake orca: aborting the run", file=sys.stderr)
        return 1
    if smd.lower() in bad_solvents:
        out.write_text(
            "    ORCA fake incomplete run\n"
            "  SCF NOT CONVERGED AFTER 125 CYCLES\n",
            encoding="utf-8",
        )
        return 0

    if smd.upper() == "WATER":
        e_ha = -100.123456789
        cds = 3.85941
        virial = 2.004042
        homo = -0.30
        lumo = 0.05
        dipole_au = 0.923
    else:
        e_ha = -100.5
        cds = 6.20062
        virial = 2.00393
        homo = -0.25
        lumo = 0.025
        dipole_au = 1.1

    e_before_cds = e_ha - cds / 627.509474

    out.write_text(
        f"""\
    {_FAKE}: ORCA SMD single point
    Route: {route.strip()}

SMD CDS free energy correction energy :   {cds:.5f}     Kcal/mol
Total energy after final integration           :  {e_before_cds:.10f} Eh
Total Energy after SMD CDS correction =   {e_ha:.12f} Eh

----------------
TOTAL SCF ENERGY
----------------

Total Energy       :   {e_ha:.14f} Eh          {e_ha * 27.211386245988:.5f} eV

Virial Ratio       :   {virial:.6f}

----------------
ORBITAL ENERGIES
----------------
NO   OCC          E(Eh)            E(eV)
 0   2.0000     -20.000000     -544.2280
 1   2.0000     {homo - 0.1:.6f}     {(homo - 0.1) * 27.211386:.4f}
 2   2.0000     {homo:.6f}     {homo * 27.211386:.4f}
 3   0.0000     {lumo:.6f}      {lumo * 27.211386:.4f}
 4   0.0000     {lumo + 0.05:.6f}      {(lumo + 0.05) * 27.211386:.4f}

------------------
MOLECULAR ORBITALS
------------------
  0   2.0000   -0.123456  0.234567
  1   2.0000    0.345678  0.456789

----------------
DIPOLE MOMENT
----------------
Magnitude (a.u.)   :      {dipole_au:.6f}
Magnitude (Debye)  :      {dipole_au * 2.541746473:.5f}

****ORCA TERMINATED NORMALLY****
""",
        encoding="utf-8",
    )
    gbw.write_text(
        f"SMD={smd}\nCHARGE={charge}\nMULT={mult}\nROUTE={route.strip()}\n",
        encoding="utf-8",
    )
    return 0


# ---------------------------------------------------------------------------
# orca_2mkl
# ---------------------------------------------------------------------------


def fake_orca_2mkl(args) -> int:
    base = Path(args[0]).name
    gbw = Path(base + ".gbw")
    molden = Path(base + ".molden.input")
    _log("orca_2mkl", f"base={base} args={' '.join(args[1:])}")
    if os.environ.get("FAKE_ORCA_2MKL_FAIL", "") == "1":
        print("fake orca_2mkl: conversion failed", file=sys.stderr)
        return 1
    if not gbw.is_file():
        print(f"fake orca_2mkl: missing {gbw}", file=sys.stderr)
        return 1
    content = gbw.read_text(encoding="utf-8")
    molden.write_text(content + "MOLDEN\n", encoding="utf-8")
    return 0


# ---------------------------------------------------------------------------
# Multiwfn
# ---------------------------------------------------------------------------


def _surface_output(smd: str, omit_mpi: bool = False) -> str:
    if smd.upper() == "WATER":
        sphericity = 0.7112
        volume = 1409.39366
        density = 1.0037
        esp_min, esp_max = -4.01244, 11.25085
        esp_avg, esp_avg_neg = 2.27119, -1.77659
        sigma_pos, sigma_neg = 4.67442, 1.11704
        nu = 0.15567578
        mpi = 3.22261
        sa_nonpolar, sa_polar = 191.70, 0.96
        skew = -0.1011547792
    else:
        sphericity = 0.8000
        volume = 1500.12345
        density = 1.1000
        esp_min, esp_max = -20.50000, 30.25000
        esp_avg, esp_avg_neg = 1.50000, -5.25000
        sigma_pos, sigma_neg = 12.34560, 23.45670
        nu = 0.30000000
        mpi = 5.50000
        sa_nonpolar, sa_polar = 200.00, 50.00
        skew = 0.2000000000

    mpi_line = (
        ""
        if omit_mpi
        else f" Molecular polarity index (MPI):   0.10000000 eV (      {mpi:.5f} kcal/mol)\n"
    )
    return f"""\
 {_FAKE}: Multiwfn quantitative molecular surface analysis
 Sphericity:   {sphericity:.4f}

 ================= Summary of surface analysis =================

 Volume:  {volume:.5f} Bohr^3  ( 220.00000 Angstrom^3)
 Estimated density according to mass and volume (M/V):    {density:.4f} g/cm^3
 Minimal value:    {esp_min:.5f} kcal/mol   Maximal value:    {esp_max:.5f} kcal/mol
 Overall surface area:         687.98152 Bohr^2  ( 192.65445 Angstrom^2)
 Positive surface area:        503.76255 Bohr^2  ( 141.06788 Angstrom^2)
 Negative surface area:        184.21897 Bohr^2  (  51.58657 Angstrom^2)
 Overall average value:    0.00361937 a.u. (      {esp_avg:.5f} kcal/mol)
 Positive average value:   0.00597824 a.u. (      3.75140 kcal/mol)
 Negative average value:  -0.00283118 a.u. (     {esp_avg_neg:.5f} kcal/mol)
 Overall variance (sigma^2_tot):  0.00001471 a.u.^2 (     5.79147 (kcal/mol)^2)
 Positive variance:        0.00001187 a.u.^2 (      {sigma_pos:.5f} (kcal/mol)^2)
 Negative variance:        0.00000284 a.u.^2 (      {sigma_neg:.5f} (kcal/mol)^2)
 Balance of charges (nu):   {nu:.8f}
 Product of sigma^2_tot and nu:   0.00000229 a.u.^2 (    0.90159 (kcal/mol)^2)
 Internal charge separation (Pi):   0.00418574 a.u. (      2.62659 kcal/mol)
{mpi_line} Nonpolar surface area (|ESP| <= 10 kcal/mol):    {sa_nonpolar:.2f} Angstrom^2  ( 99.50 %)
 Polar surface area (|ESP| > 10 kcal/mol):          {sa_polar:.2f} Angstrom^2  (  0.50 %)
 Overall skewness:        {skew:.10f}
 Positive skewness:        0.3315160857
 Negative skewness:       -0.1469724555

 Surface analysis finished!
 Total wall clock time passed during this task:    10 s
 "q": Exit program gracefully
"""


def fake_multiwfn(args) -> int:
    molden = Path(args[0])
    nt = "1"
    if "-nt" in args:
        idx = args.index("-nt")
        if idx + 1 < len(args):
            nt = args[idx + 1]
    responses = [ln.strip() for ln in sys.stdin.read().splitlines() if ln.strip()]
    molden_text = molden.read_text(encoding="utf-8", errors="replace") if molden.is_file() else ""
    m_smd = re.search(r"^SMD=(.*)$", molden_text, flags=re.MULTILINE)
    smd = m_smd.group(1).strip() if m_smd else ""
    _log(
        "multiwfn",
        f"smd={smd} nt={nt} molden={molden.name} first={responses[0] if responses else ''} "
        f"has_iso={int('0.001' in responses)} has_grid={int('0.20' in responses)} "
        f"has_q={int('q' in responses)}",
    )

    expected = ["12", "1", "1", "0.001", "2", "1", "3", "0.20", "0", "-1", "-1", "q"]
    if responses != expected:
        print("fake multiwfn: unexpected menu responses", file=sys.stderr)
        print("bad menu sequence")
        return 1

    if smd.lower() in _csv_set("FAKE_MULTIWFN_FAIL_SOLVENTS"):
        print(f" {_FAKE}: Multiwfn crashed before finishing\n")
        return 0

    omit_mpi = os.environ.get("FAKE_MULTIWFN_MISSING_FIELD", "") == "1"
    sys.stdout.write(_surface_output(smd, omit_mpi=omit_mpi))
    return 0


def main() -> int:
    if len(sys.argv) < 2:
        print("usage: fake_engines.py {mopac|orca|orca_2mkl|multiwfn} ...", file=sys.stderr)
        return 2
    engine = sys.argv[1]
    args = sys.argv[2:]
    if engine == "mopac":
        return fake_mopac(args)
    if engine == "orca":
        return fake_orca(args)
    if engine == "orca_2mkl":
        return fake_orca_2mkl(args)
    if engine == "multiwfn":
        return fake_multiwfn(args)
    print(f"unknown engine {engine!r}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
