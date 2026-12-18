"""Command-line interface for molsolvkit."""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import List, Optional

from . import __version__, orca
from .config import (
    ConfigError,
    format_solvent_table,
    parse_solvent_pair,
    resolve_engine_paths,
)
from .mopac import MOPAC_METHODS


def _positive_int(value: str) -> int:
    try:
        n = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected a positive integer, got {value!r}") from exc
    if n < 1:
        raise argparse.ArgumentTypeError(f"expected a positive integer, got {value!r}")
    return n


def _nonneg_float(value: str) -> float:
    try:
        f = float(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected a number >= 0, got {value!r}") from exc
    if f < 0:
        raise argparse.ArgumentTypeError(f"expected a number >= 0, got {value!r}")
    return f


def _auto_int(value: str) -> int:
    try:
        return int(str(value), 0)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected an integer, got {value!r}") from exc


_BASIS_NOTES = [
    ("def2-SVP", "fast screening; double-zeta (roughly 3-6x faster than def2-TZVP)"),
    ("def2-TZVP", "default; balanced triple-zeta for all elements"),
    ("def2-TZVPP", "larger triple-zeta; slower than def2-TZVP"),
    ("def2-TZVP RIJCOSX def2/J", "ORCA only: RIJCOSX + aux basis, often 2-5x faster hybrids; quote it"),
    ("6-31G*", "Pople double-zeta + polarization; light elements only"),
    ("6-31+G*", "6-31G* plus diffuse functions (anions, non-covalent complexes)"),
    ("6-311G*", "larger Pople triple-zeta split-valence"),
    ("cc-pVDZ", "correlation-consistent double-zeta"),
    ("cc-pVTZ", "correlation-consistent triple-zeta; expensive"),
]


def format_methods_table() -> str:
    """Text printed by --list-methods."""
    lines: List[str] = []
    lines.append("MOPAC Hamiltonians (--mopac-method, default PM7):")
    lines.append("  " + ", ".join(MOPAC_METHODS))
    lines.append("")
    lines.append("ORCA method labels (--qm-method -> ORCA keywords):")
    for label, mapped in orca.ORCA_METHOD_MAP.items():
        lines.append(f"  {label:<14s} -> {mapped}")
    lines.append("  Any other single label is upper-cased; a string with spaces (e.g. \"B3LYP D3BJ RIJCOSX\")")
    lines.append("  is passed to ORCA verbatim.")
    lines.append("")
    lines.append("Suggested basis strings (--qm-basis, default def2-TZVP):")
    for basis, note in _BASIS_NOTES:
        lines.append(f"  {basis:<26s} {note}")
    lines.append("")
    lines.append("Run `molsolvkit --list-solvents` for solvent presets (MOPAC EPS + ORCA SMD name).")
    lines.append("Run `molsolvkit --check ...` to print the full resolved configuration.")
    return "\n".join(lines)


EPILOG = """\
examples (Linux/macOS; paths may point to an executable or to its folder):
  # Check the three external programs
  molsolvkit --check \\
      --mopac-path "$HOME/mopac/build/mopac" \\
      --orca-path "/opt/orca/orca" \\
      --multiwfn-path "$HOME/Multiwfn/Multiwfn_noGUI"

  # Default two-solvent run: water (EPS=78.4) and 1-octanol (EPS=9.86)
  # Input may be positional, or given with --input FILE / -i FILE.
  molsolvkit examples/five_drugs.csv \\
      --mopac-path "$HOME/mopac/build/mopac" \\
      --orca-path "/opt/orca/orca" \\
      --multiwfn-path "$HOME/Multiwfn/Multiwfn_noGUI" \\
      --jobs 2 --qm-threads 8 \\
      -o final.csv

  # Explore the available choices
  molsolvkit --list-solvents
  molsolvkit --list-methods

  # Faster screen: smaller basis, geometry optimization still at PM7
  molsolvkit molecules.csv ... --qm-basis def2-SVP --jobs 4

  # Faster ORCA hybrid SCF at the same B3LYP/def2-TZVP level (quote the basis!)
  molsolvkit molecules.csv ... --qm-basis "def2-TZVP RIJCOSX def2/J" --qm-threads 8

  # Different methods / extra keywords / custom solvent pair
  molsolvkit molecules.csv ... --mopac-method PM6 --qm-method b3lyp-d3bj
  molsolvkit molecules.csv ... --qm-extra CHELPG --no-surface
  molsolvkit molecules.csv ... --polar water:78.4:WATER --nonpolar hexane:1.89:N-HEXANE

  # Windows (PowerShell): same options with .exe paths, e.g.
  #   --mopac-path "C:\\MOPAC2016\\MOPAC2016.exe" --orca-path "C:\\ORCA\\orca.exe"
  #   --multiwfn-path "C:\\Multiwfn\\Multiwfn_noGUI.exe" --qm-threads 4

Defaults: RDKit 3D -> MOPAC PM7 COSMO geometry optimization (EPS per solvent)
-> ORCA B3LYP/def2-TZVP SMD single point -> Multiwfn surface analysis.
The CSV contains 27 QM + 28 molecular-surface descriptors for the two
solvents, in Hartree / a.u. / kcal/mol / Angstrom as documented in the README.
Results are cached in <output_stem>_work/ so an interrupted batch can be
resumed by running the same command again (use --force to recompute all).
"""


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="molsolvkit",
        description="Two-solvent quantum solvation descriptors from SMILES: "
        "MOPAC COSMO geometry optimization, ORCA SMD single points and Multiwfn "
        "molecular-surface analysis in one CSV.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--version", action="version", version=f"molsolvkit {__version__}")
    parser.add_argument(
        "--list-solvents",
        action="store_true",
        help="Print built-in solvent presets (label, MOPAC EPS, ORCA SMD name, aliases) and exit.",
    )
    parser.add_argument(
        "--list-methods",
        action="store_true",
        help="Print MOPAC Hamiltonians, ORCA method labels and suggested basis sets, and exit.",
    )
    parser.add_argument(
        "input_file",
        nargs="?",
        metavar="FILE",
        help="Input CSV/TSV/XLSX/TXT/SMI file (positional form, same as --input FILE / -i FILE).",
    )

    src = parser.add_mutually_exclusive_group()
    src.add_argument(
        "--input", "-i",
        metavar="FILE",
        help="Input CSV/TSV/XLSX/TXT/SMI with SMILES (short form: -i FILE; positional FILE also works).",
    )
    src.add_argument(
        "--smiles", nargs="+", metavar="SMILES",
        help="One or more SMILES strings instead of an input file (IDs mol_0001, mol_0002, ...).",
    )

    parser.add_argument("--smiles-col", default=None, help="Name of the SMILES column (auto-detected: smiles, SMI, canonical_smiles, ...).")
    parser.add_argument("--id-col", default=None, help="Name of the molecule ID column (auto-detected: id, name, mol_id, ...; default IDs mol_0001, ...).")
    parser.add_argument("--charge-col", default=None, help="Name of the charge column (optional; default: formal charge from the SMILES).")
    parser.add_argument("--mult-col", default=None, help="Name of the multiplicity column (optional; default: 1 + radical electrons from the SMILES).")
    parser.add_argument("--sheet", default=None, help="Sheet name or index for .xlsx input (default: first sheet).")
    parser.add_argument("-o", "--output", default=None, help="Output CSV path (default: <input_stem>_descriptors.csv, or descriptors.csv with --smiles).")

    g = parser.add_argument_group("external programs (paths may be executables or installation folders)")
    g.add_argument("--mopac-path", default=None, help="MOPAC executable or installation folder (default: search PATH).")
    g.add_argument("--orca-path", default=None, help="ORCA executable or installation folder (default: search PATH).")
    g.add_argument("--multiwfn-path", default=None, help="Multiwfn executable or folder (required unless --no-surface; default: search PATH).")
    g.add_argument("--orca-2mkl", default=None, help="orca_2mkl executable (default: beside ORCA, then PATH).")
    g.add_argument("--no-surface", action="store_true", help="Skip Multiwfn surface analysis: output only the 27 QM descriptors (no Multiwfn/orca_2mkl needed).")
    g.add_argument("--check", action="store_true", help="Resolve engine paths/solvents/threads and print the configuration, then exit (no input needed).")

    g = parser.add_argument_group("solvents (one polar + one non-polar slot)")
    g.add_argument(
        "--polar", default="water:78.4:WATER", metavar="NAME[:EPS[:SMD]]",
        help="Polar solvent: preset name (water, ethanol, methanol, acetone, dmso, ...), PRESET:EPS, or NAME:EPS:ORCA_SMD_NAME (default: water:78.4:WATER).",
    )
    g.add_argument(
        "--nonpolar", default="octanol:9.86:1-OCTANOL", metavar="NAME[:EPS[:SMD]]",
        help="Non-polar/apolar solvent: preset name (octanol, hexane, cyclohexane, toluene, chloroform, dcm, thf, ...) or NAME:EPS:ORCA_SMD_NAME (default: octanol:9.86:1-OCTANOL).",
    )
    g.add_argument(
        "--legacy-softness", action="store_true",
        help="Use old softness convention S = 1/eta (default: S = 1/(2*eta) = 1/gap), both in Hartree^-1.",
    )

    g = parser.add_argument_group("MOPAC (COSMO geometry optimization in each solvent)")
    g.add_argument(
        "--mopac-method", type=str.upper, choices=MOPAC_METHODS, default="PM7",
        help="MOPAC Hamiltonian (default: PM7; run --list-methods for the full list).",
    )
    g.add_argument("--mopac-task", choices=["opt", "sp"], default="opt", help="Geometry optimization or single point from the RDKit geometry (default: opt).")
    g.add_argument("--mopac-threads", type=_positive_int, default=1, help="Threads per MOPAC job; keep 1 when running --jobs > 1 (default: 1).")
    g.add_argument(
        "--mopac-keywords", default=None,
        help="Extra MOPAC keywords; replaces the default 'EF GNORM=1.0' for opt (empty for sp). Example: 'EF GNORM=0.01 PRECISE'.",
    )

    g = parser.add_argument_group("ORCA (SMD single point in each solvent)")
    g.add_argument(
        "--qm-method", default="b3lyp",
        help="ORCA method label or keywords (default: b3lyp; e.g. b3lyp-d3bj, pbe0, pbe0-d3bj, wb97x-d3, m06-2x; run --list-methods).",
    )
    g.add_argument(
        "--qm-basis", default="def2-TZVP",
        help="Basis set or ORCA basis/aux keywords (default: def2-TZVP; e.g. def2-SVP, 6-31G*, 'def2-TZVP RIJCOSX def2/J'; run --list-methods).",
    )
    g.add_argument(
        "--qm-threads", type=_positive_int, default=None,
        help="Threads per ORCA job (default: auto = logical CPUs / --jobs on Linux/macOS, 1 on Windows).",
    )
    g.add_argument("--qm-memory-mb", type=_positive_int, default=4000, help="Memory budget per ORCA job in MB, split across threads (default: 4000).")
    g.add_argument(
        "--qm-extra", default="",
        help="Extra ORCA keywords: a single line (e.g. 'CHELPG' or 'RIJCOSX def2/J') is appended to the ! line; multi-line or %%-block text is inserted before the coordinates.",
    )
    g.add_argument("--fallback-rdkit", action="store_true", help="If MOPAC fails, still run ORCA on the RDKit geometry instead of skipping that solvent.")
    g.add_argument("--multiwfn-threads", type=_positive_int, default=None, help="Threads for Multiwfn surface analysis (default: auto = logical CPUs / --jobs).")

    g = parser.add_argument_group("run options")
    g.add_argument("--jobs", "-j", type=_positive_int, default=1, help="Molecules processed in parallel; keep jobs x qm-threads within your CPU allocation (default: 1).")
    g.add_argument("--work-dir", default=None, help="Directory for raw engine files, logs and cache (default: <output_stem>_work next to the output CSV).")
    g.add_argument("--force", action="store_true", help="Ignore cached results and recompute every stage.")
    g.add_argument("--timeout", type=_nonneg_float, default=0.0, help="Timeout per external program call in seconds (process tree is killed); 0 = no timeout (default: 0).")
    g.add_argument("--conformers", type=_positive_int, default=1, help="Number of RDKit conformers generated and ranked by MMFF94s/UFF (default: 1).")
    g.add_argument("--seed", type=_auto_int, default=0xF00D, help="Random seed for RDKit embedding, decimal or hex (default: 0xF00D).")
    g.add_argument("--largest-fragment", action="store_true", help="Keep only the largest fragment before computing (useful for salts/solvates).")
    g.add_argument("--rdkit-descriptors", action="store_true", help="Also include 13 optional RDKit 2D descriptor columns (rdkit_*).")
    return parser


def _default_output_path(input_path: Optional[str]) -> Path:
    if input_path:
        inp = Path(os.path.expandvars(os.path.expanduser(input_path)))
        return inp.with_name(inp.stem + "_descriptors.csv")
    return Path.cwd() / "descriptors.csv"


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.list_solvents:
        print(format_solvent_table())
        print("\nCustom spec: NAME:EPS:ORCA_SMD_NAME (e.g. octanol:9.86:1-OCTANOL)")
        print("EPS is passed to MOPAC as EPS=<value> (COSMO); SMD name is used by ORCA.")
        return 0
    if args.list_methods:
        print(format_methods_table())
        return 0

    if args.input_file and args.input:
        print("ERROR: give the input file either positionally or with --input/-i, not both.", file=sys.stderr)
        return 2
    if args.input_file and args.smiles:
        print("ERROR: use either an input FILE or --smiles, not both.", file=sys.stderr)
        return 2
    input_path = args.input or args.input_file

    include_surface = not args.no_surface
    try:
        paths = resolve_engine_paths(
            mopac_path=args.mopac_path,
            orca_path=args.orca_path,
            multiwfn_path=args.multiwfn_path,
            orca_2mkl_path=args.orca_2mkl,
            require_surface=include_surface,
        )
        polar, nonpolar = parse_solvent_pair(args.polar, args.nonpolar)
        qm_label = orca.normalize_orca_method(args.qm_method)
        if not str(args.qm_basis).strip():
            raise ConfigError("--qm-basis must not be empty")
    except (ConfigError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    cpu = os.cpu_count() or 1
    jobs = max(1, int(args.jobs))
    if args.qm_threads is not None:
        qm_threads = int(args.qm_threads)
    elif os.name == "nt":
        # ORCA parallel runs on Windows need MPI; default to serial there.
        qm_threads = 1
    else:
        qm_threads = max(1, cpu // jobs)
    surface_threads = int(args.multiwfn_threads) if args.multiwfn_threads is not None else max(1, cpu // jobs)

    if args.mopac_keywords is not None:
        mopac_keywords = args.mopac_keywords
    else:
        mopac_keywords = "EF GNORM=1.0" if args.mopac_task == "opt" else ""

    if args.check:
        print("molsolvkit configuration check")
        print(f"  MOPAC executable   : {paths.mopac}")
        print(f"  ORCA executable    : {paths.orca}")
        print(f"  orca_2mkl          : {paths.orca_2mkl if include_surface else 'not required (--no-surface)'}")
        print(f"  Multiwfn executable: {paths.multiwfn if include_surface else 'disabled (--no-surface)'}")
        print(f'  Polar solvent      : {polar.display} -> MOPAC EPS={polar.eps:g}, ORCA SMD "{polar.smd}"')
        print(f'  Nonpolar solvent   : {nonpolar.display} -> MOPAC EPS={nonpolar.eps:g}, ORCA SMD "{nonpolar.smd}"')
        print(f"  MOPAC method/task  : {args.mopac_method} ({args.mopac_task}); keywords: {mopac_keywords or '(none)'}")
        print(f"  ORCA method/basis  : {qm_label} / {' '.join(str(args.qm_basis).split())}")
        print(f"  Threads            : jobs={jobs}, ORCA={qm_threads}, Multiwfn={surface_threads}")
        print(f"  Softness           : {'S = 1/eta (legacy)' if args.legacy_softness else 'S = 1/(2*eta)'} [Hartree^-1]")
        print(f"  Surface analysis   : {'enabled (28 surface descriptors)' if include_surface else 'disabled (27 QM descriptors only)'}")
        print(f"  RDKit columns      : {'included (rdkit_*)' if args.rdkit_descriptors else 'not included (structure generation only)'}")
        print(f"  CPU threads        : {cpu}")
        try:
            import rdkit  # type: ignore

            print(f"  RDKit              : {rdkit.__version__}")
        except Exception as exc:  # pragma: no cover
            print(f"  RDKit              : NOT AVAILABLE ({exc})")
        return 0

    if not input_path and not args.smiles:
        print(
            "ERROR: give an input FILE (molsolvkit FILE ..., --input FILE or -i FILE) or "
            "--smiles SMILES [SMILES ...] (or use --check / --list-solvents / --list-methods).",
            file=sys.stderr,
        )
        return 2

    try:
        from .inputs import InputError, load_molecules
        from .pipeline import RunConfig, run_pipeline
    except ImportError as exc:
        print(
            f"ERROR: missing Python dependency: {exc}. "
            "Install requirements with: pip install -r requirements.txt",
            file=sys.stderr,
        )
        return 2

    try:
        molecules = load_molecules(
            input_path=input_path,
            smiles_list=args.smiles,
            smiles_col=args.smiles_col,
            id_col=args.id_col,
            charge_col=args.charge_col,
            mult_col=args.mult_col,
            sheet_name=args.sheet,
        )
    except InputError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    if args.output:
        out_path = Path(os.path.expandvars(os.path.expanduser(args.output)))
    else:
        out_path = _default_output_path(input_path)
    if args.work_dir:
        work_dir = Path(os.path.expandvars(os.path.expanduser(args.work_dir)))
    else:
        work_dir = out_path.parent / (out_path.stem + "_work")

    try:
        out_path.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        print(f"ERROR: could not create output directory '{out_path.parent}': {exc}", file=sys.stderr)
        return 2

    cfg = RunConfig(
        paths=paths,
        polar=polar,
        nonpolar=nonpolar,
        mopac_method=args.mopac_method,
        mopac_task=args.mopac_task,
        mopac_threads=int(args.mopac_threads),
        mopac_keywords=mopac_keywords,
        qm_method=args.qm_method,
        qm_basis=args.qm_basis,
        qm_threads=qm_threads,
        qm_memory_mb=int(args.qm_memory_mb),
        qm_extra=args.qm_extra or "",
        surface_threads=surface_threads,
        include_surface=include_surface,
        fallback_rdkit=bool(args.fallback_rdkit),
        legacy_softness=bool(args.legacy_softness),
        jobs=jobs,
        work_dir=str(work_dir),
        timeout=float(args.timeout),
        force=bool(args.force),
        conformers=int(args.conformers),
        seed=int(args.seed),
        largest_fragment=bool(args.largest_fragment),
        rdkit_descriptors=bool(args.rdkit_descriptors),
    )

    n_qm = 27
    n_surf = 28 if include_surface else 0
    print(f"molsolvkit {__version__}: {len(molecules)} molecule(s)")
    print(f"  MOPAC    : {paths.mopac}  [{args.mopac_method}, {args.mopac_task}; EPS={polar.eps:g} ({polar.display}), {nonpolar.eps:g} ({nonpolar.display})]")
    print(f"  ORCA     : {paths.orca}  [{qm_label}/{ ' '.join(str(args.qm_basis).split())}, SMD {polar.smd} / {nonpolar.smd}]")
    if include_surface:
        print(f"  Multiwfn : {paths.multiwfn}  [orca_2mkl: {paths.orca_2mkl}]")
    print(f"  Output   : {out_path}  [{n_qm} QM + {n_surf} surface descriptors]")
    print(f"  Work dir : {work_dir}  (jobs={jobs}, ORCA threads={qm_threads}, Multiwfn threads={surface_threads})", flush=True)

    try:
        df = run_pipeline(cfg, molecules)
    except KeyboardInterrupt:
        try:
            from .runner import terminate_active_processes

            terminate_active_processes()
        except Exception:
            pass
        print(
            "\nInterrupted. Completed stages are cached in the work directory; "
            "rerun the same command to resume.",
            file=sys.stderr,
        )
        return 130
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    try:
        df.to_csv(out_path, index=False, encoding="utf-8")
    except OSError as exc:
        print(f"ERROR: could not write '{out_path}': {exc}", file=sys.stderr)
        return 1

    counts = df["status"].value_counts().to_dict() if "status" in df.columns else {}
    print(
        f"Done: wrote {len(df)} row(s) to {out_path} "
        f"(ok={int(counts.get('ok', 0))}, partial={int(counts.get('partial', 0))}, "
        f"failed={int(counts.get('failed', 0))})"
    )
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
