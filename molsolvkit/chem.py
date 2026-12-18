"""RDKit based molecule preparation: parsing, descriptors, 3D embedding."""

from __future__ import annotations

import hashlib
import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
except ImportError as exc:  # pragma: no cover - exercised only without rdkit
    raise ImportError(
        "RDKit is required for molsolvkit. Install it with: pip install rdkit"
    ) from exc

# Keep console output readable; per-molecule failures are reported in the CSV.
RDLogger.DisableLog("rdApp.*")


class MoleculeError(Exception):
    """Raised when a SMILES/charge/multiplicity entry cannot be prepared."""


# RDKit descriptor keys (CSV columns are "rdkit_<key>").
RDKIT_KEYS = [
    "formula",
    "mol_wt",
    "logp",
    "tpsa",
    "hbd",
    "hba",
    "rotatable_bonds",
    "rings",
    "aromatic_rings",
    "fraction_csp3",
    "heavy_atoms",
    "heteroatoms",
    "radical_electrons",
]
RDKIT_INT_KEYS = [
    "hbd",
    "hba",
    "rotatable_bonds",
    "rings",
    "aromatic_rings",
    "heavy_atoms",
    "heteroatoms",
    "radical_electrons",
]


def _largest_fragment(mol: "Chem.Mol") -> "Chem.Mol":
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if len(frags) <= 1:
        return mol
    return max(frags, key=lambda m: (m.GetNumHeavyAtoms(), m.GetNumAtoms()))


def rdkit_descriptors(mol: "Chem.Mol") -> Dict[str, Any]:
    """Compute a compact set of RDKit 2D descriptors on a heavy-atom molecule."""
    out: Dict[str, Any] = {}

    def _safe(fn):
        try:
            return fn()
        except Exception:
            return None

    out["formula"] = _safe(lambda: rdMolDescriptors.CalcMolFormula(mol))

    numeric = {
        "mol_wt": lambda: Descriptors.MolWt(mol),
        "logp": lambda: Descriptors.MolLogP(mol),
        "tpsa": lambda: Descriptors.TPSA(mol),
        "hbd": lambda: Descriptors.NumHDonors(mol),
        "hba": lambda: Descriptors.NumHAcceptors(mol),
        "rotatable_bonds": lambda: Descriptors.NumRotatableBonds(mol),
        "rings": lambda: Descriptors.RingCount(mol),
        "aromatic_rings": lambda: Descriptors.NumAromaticRings(mol),
        "fraction_csp3": lambda: Descriptors.FractionCSP3(mol),
        "heavy_atoms": lambda: Descriptors.HeavyAtomCount(mol),
        "heteroatoms": lambda: Descriptors.NumHeteroatoms(mol),
        "radical_electrons": lambda: Descriptors.NumRadicalElectrons(mol),
    }
    for key, fn in numeric.items():
        val = _safe(fn)
        if val is None:
            out[key] = None
        elif key in RDKIT_INT_KEYS:
            out[key] = int(val)
        else:
            out[key] = float(val)
    return out


# Backwards-compatible short alias.
rdkit_2d_descriptors = rdkit_descriptors


def _parse_int(value: Any, label: str) -> Optional[int]:
    if value is None:
        return None
    if isinstance(value, bool):
        raise MoleculeError(f"invalid {label} value: {value!r}")
    if isinstance(value, int):
        return int(value)
    if isinstance(value, float):
        if math.isnan(value):
            return None
        if float(value).is_integer():
            return int(value)
        raise MoleculeError(f"invalid {label} value (must be an integer): {value!r}")
    text = str(value).strip()
    if text == "" or text.lower() in ("nan", "none", "null", "na"):
        return None
    try:
        num = float(text)
    except ValueError as exc:
        raise MoleculeError(f"invalid {label} value (must be an integer): {text!r}") from exc
    if not math.isfinite(num) or not num.is_integer():
        raise MoleculeError(f"invalid {label} value (must be an integer): {text!r}")
    return int(num)


def _optimize_conformers(mol_h: "Chem.Mol", cids: Sequence[int]) -> Tuple[int, Optional[str]]:
    """Optimize all conformers and return (best_conf_id, force_field_used)."""
    n = len(cids)

    def _pick(energies: Sequence[float]) -> int:
        best_i = min(range(n), key=lambda i: energies[i] if math.isfinite(energies[i]) else float("inf"))
        return int(cids[best_i])

    # Prefer MMFF94s, then UFF, then leave the embedded geometry untouched.
    try:
        if AllChem.MMFFHasAllMoleculeParams(mol_h):
            res = AllChem.MMFFOptimizeMoleculeConfs(
                mol_h, numThreads=1, maxIters=2000, mmffVariant="MMFF94s"
            )
            if res and len(res) == n:
                return _pick([float(e) for _, e in res]), "MMFF94s"
    except Exception:
        pass

    try:
        if AllChem.UFFHasAllMoleculeParams(mol_h):
            res = AllChem.UFFOptimizeMoleculeConfs(mol_h, numThreads=1, maxIters=2000)
            if res and len(res) == n:
                return _pick([float(e) for _, e in res]), "UFF"
    except Exception:
        pass

    return int(cids[0]), None


def prepare_molecule(
    smiles: str,
    charge: Any = None,
    multiplicity: Any = None,
    seed: int = 0xF00D,
    n_conformers: int = 1,
    largest_fragment: bool = False,
) -> Dict[str, Any]:
    """Parse SMILES, resolve charge/multiplicity, embed 3D conformer(s).

    Returns a dict with canonical_smiles, charge, multiplicity, electrons,
    symbols, coords, descriptors, force_field.
    """
    if smiles is None or str(smiles).strip() == "":
        raise MoleculeError("empty SMILES")
    smiles = str(smiles).strip()

    charge_in = _parse_int(charge, "charge")
    mult_in = _parse_int(multiplicity, "multiplicity")

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise MoleculeError(f"RDKit could not parse SMILES: {smiles!r}")

    if largest_fragment:
        mol = _largest_fragment(mol)
        Chem.SanitizeMol(mol)

    canonical = Chem.MolToSmiles(mol)
    if charge_in is None:
        charge = int(Chem.GetFormalCharge(mol))
    else:
        charge = int(charge_in)

    # Count electrons and radicals on the H-complete graph: bracket atoms such
    # as [NH4+] or [CH3] store hydrogens as counts until AddHs materializes them.
    mol_h = Chem.AddHs(mol)
    electrons = int(sum(atom.GetAtomicNum() for atom in mol_h.GetAtoms()) - charge)
    if electrons < 1:
        raise MoleculeError(f"charge {charge:+d} leaves no electrons for {canonical!r}")

    radicals = int(sum(atom.GetNumRadicalElectrons() for atom in mol_h.GetAtoms()))
    if mult_in is not None:
        mult = int(mult_in)
        if mult < 1:
            raise MoleculeError(f"multiplicity must be >= 1, got {mult}")
        if mult - 1 > electrons or (electrons - (mult - 1)) % 2 != 0:
            raise MoleculeError(
                f"inconsistent charge/multiplicity: {electrons} electrons, charge {charge:+d}, "
                f"multiplicity {mult}"
            )
    else:
        mult = radicals + 1 if radicals > 0 else 1
        if mult - 1 > electrons or (electrons - (mult - 1)) % 2 != 0:
            mult = 2 if electrons % 2 else 1

    descriptors = rdkit_descriptors(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed) & 0x7FFFFFFF
    params.numThreads = 1
    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=max(1, int(n_conformers)), params=params))
    if not cids:
        # Retry with random starting coordinates (more robust for awkward cages).
        params.useRandomCoords = True
        params.maxIterations = 2000
        params.randomSeed = (int(seed) + 104729) & 0x7FFFFFFF
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=max(1, int(n_conformers)), params=params))
    if not cids:
        raise MoleculeError(f"RDKit could not generate a 3D conformer for {smiles!r}")

    best_cid, force_field = _optimize_conformers(mol_h, cids)
    conf = mol_h.GetConformer(best_cid)

    symbols: List[str] = []
    coords: List[Tuple[float, float, float]] = []
    for atom in mol_h.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        x, y, z = float(pos.x), float(pos.y), float(pos.z)
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
            raise MoleculeError(f"RDKit returned non-finite coordinates for {smiles!r}")
        symbols.append(atom.GetSymbol())
        coords.append((x, y, z))

    return {
        "canonical_smiles": canonical,
        "charge": charge,
        "multiplicity": mult,
        "electrons": electrons,
        "symbols": symbols,
        "coords": coords,
        "descriptors": descriptors,
        "force_field": force_field,
    }


def format_xyz(symbols: Sequence[str], coords: Sequence[Sequence[float]], comment: str = "") -> str:
    """Return a standard XYZ file as text."""
    lines = [str(len(symbols)), comment.replace("\n", " ")]
    for sym, (x, y, z) in zip(symbols, coords):
        lines.append(f"{sym:<2s} {x: .8f} {y: .8f} {z: .8f}")
    return "\n".join(lines) + "\n"


def read_xyz(text: str) -> Tuple[List[str], List[Tuple[float, float, float]]]:
    """Parse a standard XYZ string into (symbols, coords)."""
    lines = text.splitlines()
    if len(lines) < 2:
        raise ValueError("XYZ text is too short")
    n = int(lines[0].strip())
    symbols: List[str] = []
    coords: List[Tuple[float, float, float]] = []
    for line in lines[2 : 2 + n]:
        parts = line.split()
        if len(parts) < 4:
            raise ValueError(f"bad XYZ atom line: {line!r}")
        symbols.append(parts[0])
        coords.append((float(parts[1]), float(parts[2]), float(parts[3])))
    if len(symbols) != n:
        raise ValueError(f"XYZ declares {n} atoms but contains {len(symbols)}")
    return symbols, coords


def coordinates_hash(symbols: Sequence[str], coords: Sequence[Sequence[float]]) -> str:
    """Stable hash of a geometry, used to validate cached results."""
    payload = ";".join(
        f"{sym.capitalize()}:{x:.6f},{y:.6f},{z:.6f}"
        for sym, (x, y, z) in zip(symbols, coords)
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()
