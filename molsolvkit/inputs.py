"""Reading molecule inputs (CSV, TSV, XLSX, SMI/TXT, or --smiles)."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

import pandas as pd


class InputError(Exception):
    """Raised when the input file cannot be read or a required column is missing."""


SMILES_CANDIDATES = [
    "smiles",
    "smile",
    "smi",
    "canonical_smiles",
    "canonical smiles",
    "isomeric_smiles",
    "isomeric smiles",
    "structure",
]
ID_CANDIDATES = [
    "id",
    "name",
    "mol_id",
    "molecule_id",
    "compound_id",
    "compound",
    "ligand",
    "title",
]
CHARGE_CANDIDATES = ["charge", "formal_charge", "formal charge", "q"]
MULT_CANDIDATES = ["multiplicity", "mult", "spin_multiplicity", "2s+1", "ms"]


def _norm(name: Any) -> str:
    return str(name).strip().lower()


def _find_col(columns: Sequence[Any], candidates: Sequence[str]) -> Optional[Any]:
    lookup = {_norm(c): c for c in columns}
    for cand in candidates:
        if cand in lookup:
            return lookup[cand]
    return None


def _clean_cell(value: Any) -> Any:
    """Convert pandas NaN/NA to None, strip whitespace from strings."""
    if value is None:
        return None
    try:
        if pd.isna(value):
            return None
    except (TypeError, ValueError):
        pass
    if isinstance(value, str):
        return value.strip()
    return value


def _records_from_dataframe(
    df: pd.DataFrame,
    source: str,
    smiles_col: Optional[str] = None,
    id_col: Optional[str] = None,
    charge_col: Optional[str] = None,
    mult_col: Optional[str] = None,
) -> List[Dict[str, Any]]:
    if df.empty:
        raise InputError(f"no rows found in {source}")

    cols = list(df.columns)

    def _resolve(explicit: Optional[str], candidates: Sequence[str], label: str, required: bool) -> Optional[Any]:
        if explicit:
            lookup = {_norm(c): c for c in cols}
            if _norm(explicit) not in lookup:
                raise InputError(
                    f"{label} column {explicit!r} not found in {source}. "
                    f"Available columns: {', '.join(map(str, cols))}"
                )
            return lookup[_norm(explicit)]
        found = _find_col(cols, candidates)
        if found is None and required:
            raise InputError(
                f"could not find a {label} column in {source}. "
                f"Available columns: {', '.join(map(str, cols))}. "
                f"Use --{label}-col to name it explicitly."
            )
        return found

    smiles_key = _resolve(smiles_col, SMILES_CANDIDATES, "smiles", True)
    id_key = _resolve(id_col, ID_CANDIDATES, "id", False)
    charge_key = _resolve(charge_col, CHARGE_CANDIDATES, "charge", False)
    mult_key = _resolve(mult_col, MULT_CANDIDATES, "mult", False)

    out: List[Dict[str, Any]] = []
    for pos, (_, series) in enumerate(df.iterrows(), start=1):
        smiles = _clean_cell(series[smiles_key])
        mol_id = _clean_cell(series[id_key]) if id_key is not None else None
        if mol_id is None or str(mol_id) == "":
            mol_id = f"mol_{pos:04d}"
        else:
            mol_id = str(mol_id)
        out.append(
            {
                "id": mol_id,
                "smiles": None if smiles is None else str(smiles),
                "charge": _clean_cell(series[charge_key]) if charge_key is not None else None,
                "multiplicity": _clean_cell(series[mult_key]) if mult_key is not None else None,
            }
        )
    return out


def _read_table(path: Path, sheet_name: Optional[str] = None) -> pd.DataFrame:
    suffix = path.suffix.lower()
    try:
        if suffix in (".xlsx", ".xls"):
            kwargs: Dict[str, Any] = {"dtype": object}
            if sheet_name is not None:
                sheet: Any = int(sheet_name) if str(sheet_name).isdigit() else sheet_name
                kwargs["sheet_name"] = sheet
            return pd.read_excel(path, **kwargs)
        if suffix == ".tsv":
            return pd.read_csv(path, sep="\t", dtype=object)
        if suffix == ".csv":
            return pd.read_csv(path, dtype=object)
        # .txt and anything else table-like: let pandas sniff the delimiter.
        return pd.read_csv(path, sep=None, engine="python", dtype=object)
    except Exception as exc:
        raise InputError(f"could not read {path}: {exc}") from exc


def _read_smi(path: Path) -> List[Dict[str, Any]]:
    """Read a whitespace separated .smi file: SMILES [name] per line."""
    try:
        text = path.read_text(encoding="utf-8-sig", errors="replace")
    except OSError as exc:
        raise InputError(f"could not read {path}: {exc}") from exc
    out: List[Dict[str, Any]] = []
    pos = 0
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        pos += 1
        smiles = parts[0]
        mol_id = parts[1] if len(parts) > 1 else f"mol_{pos:04d}"
        out.append({"id": mol_id, "smiles": smiles, "charge": None, "multiplicity": None})
    if not out:
        raise InputError(f"no SMILES entries found in {path}")
    return out


def load_molecules(
    input_path: Optional[str] = None,
    smiles_list: Optional[Sequence[str]] = None,
    smiles_col: Optional[str] = None,
    id_col: Optional[str] = None,
    charge_col: Optional[str] = None,
    mult_col: Optional[str] = None,
    sheet_name: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """Load molecules from a file or a list of SMILES strings."""
    if smiles_list:
        out = []
        for i, smi in enumerate(smiles_list, start=1):
            out.append(
                {
                    "id": f"mol_{i:04d}",
                    "smiles": str(smi).strip(),
                    "charge": None,
                    "multiplicity": None,
                }
            )
        return out

    if not input_path:
        raise InputError("no input given: use --input FILE or --smiles SMILES ...")

    path = Path(os.path.expandvars(os.path.expanduser(input_path)))
    if not path.is_file():
        raise InputError(f"input file not found: {path}")

    if path.suffix.lower() == ".smi":
        if any([smiles_col, id_col, charge_col, mult_col, sheet_name]):
            raise InputError("column options are not used with .smi files")
        return _read_smi(path)

    df = _read_table(path, sheet_name=sheet_name)
    return _records_from_dataframe(
        df,
        str(path),
        smiles_col=smiles_col,
        id_col=id_col,
        charge_col=charge_col,
        mult_col=mult_col,
    )
