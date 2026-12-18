"""End-to-end pipeline: RDKit -> MOPAC (COSMO EPS) -> ORCA SMD -> Multiwfn -> CSV row."""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd

from . import mopac, orca, surface
from .chem import (
    RDKIT_INT_KEYS,
    RDKIT_KEYS,
    coordinates_hash,
    format_xyz,
    prepare_molecule,
)
from .config import EnginePaths, SolventConfig
from .qm_descriptors import (
    DELTA_E_TEMPLATE,
    QM_COLUMN_TEMPLATES,
    QM_VALUE_KEYS,
    SURFACE_COLUMN_TEMPLATES,
    SURFACE_VALUE_KEYS,
    assemble_solvent_values,
    round_descriptor_value,
)
from .runner import clean_error, terminate_active_processes

_CANCEL = threading.Event()


@dataclass
class RunConfig:
    paths: EnginePaths
    polar: SolventConfig
    nonpolar: SolventConfig
    mopac_method: str = "PM7"
    mopac_task: str = "opt"
    mopac_threads: int = 1
    mopac_keywords: str = "EF GNORM=1.0"
    qm_method: str = "b3lyp"
    qm_basis: str = "def2-TZVP"
    qm_threads: int = 1
    qm_memory_mb: int = 4000
    qm_extra: str = ""
    surface_threads: int = 1
    include_surface: bool = True
    fallback_rdkit: bool = False
    legacy_softness: bool = False
    jobs: int = 1
    work_dir: str = "molsolvkit_work"
    timeout: float = 0.0
    force: bool = False
    conformers: int = 1
    seed: int = 0xF00D
    largest_fragment: bool = False
    rdkit_descriptors: bool = False

    def qm_method_label(self) -> str:
        return orca.normalize_orca_method(self.qm_method)

    def solvents(self) -> List[Tuple[str, SolventConfig]]:
        return [("polar", self.polar), ("nonpolar", self.nonpolar)]


def _meta_columns() -> List[str]:
    return [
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


def build_columns(cfg: RunConfig) -> List[str]:
    """Return the deterministic CSV column order for this configuration."""
    cols = _meta_columns()
    p_suffix = cfg.polar.display
    n_suffix = cfg.nonpolar.display
    for suffix in (p_suffix, n_suffix):
        cols += [QM_COLUMN_TEMPLATES[k].format(s=suffix) for k in QM_VALUE_KEYS]
    cols.append(DELTA_E_TEMPLATE.format(nonpolar=n_suffix, polar=p_suffix))
    if cfg.include_surface:
        for suffix in (p_suffix, n_suffix):
            cols += [SURFACE_COLUMN_TEMPLATES[k].format(s=suffix) for k in SURFACE_VALUE_KEYS]
    if cfg.rdkit_descriptors:
        cols += ["rdkit_" + k for k in RDKIT_KEYS]
    return cols


def safe_name(name: Any) -> str:
    s = re.sub(r"[^A-Za-z0-9._-]+", "_", str(name)).strip("._-")
    s = re.sub(r"_+", "_", s)
    return s[:40] or "mol"


def _fingerprint(payload: Dict[str, Any]) -> str:
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def _load_cached(path: Path, fingerprint: str) -> Optional[Dict[str, Any]]:
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(data, dict):
        return None
    if data.get("fingerprint") != fingerprint or data.get("status") != "ok":
        return None
    return data


def _write_json(path: Path, data: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False), encoding="utf-8")
    os.replace(tmp, path)


def _init_row(
    raw: Dict[str, Any],
    cfg: RunConfig,
    columns: List[str],
    qm_label: str,
) -> Dict[str, Any]:
    row: Dict[str, Any] = {c: None for c in columns}
    row["id"] = raw.get("id")
    row["smiles"] = raw.get("smiles")
    row["polar_solvent"] = cfg.polar.display
    row["polar_eps"] = float(cfg.polar.eps)
    row["polar_smd_solvent"] = cfg.polar.smd
    row["nonpolar_solvent"] = cfg.nonpolar.display
    row["nonpolar_eps"] = float(cfg.nonpolar.eps)
    row["nonpolar_smd_solvent"] = cfg.nonpolar.smd
    row["mopac_method"] = cfg.mopac_method
    row["qm_method"] = qm_label
    row["qm_basis"] = " ".join(str(cfg.qm_basis).split())
    row["status"] = "pending"
    row["polar_status"] = "not_run"
    row["nonpolar_status"] = "not_run"
    return row


def _fill_rdkit(row: Dict[str, Any], descriptors: Dict[str, Any]) -> None:
    for key in RDKIT_KEYS:
        col = "rdkit_" + key
        if col not in row:
            continue
        val = descriptors.get(key)
        if key == "formula":
            row[col] = str(val) if val is not None else None
        elif key in RDKIT_INT_KEYS:
            try:
                row[col] = int(val) if val is not None else None
            except (TypeError, ValueError):
                row[col] = None
        else:
            if val is None:
                row[col] = None
                continue
            try:
                f = float(val)
            except (TypeError, ValueError):
                row[col] = None
                continue
            row[col] = round(f, 6) if math.isfinite(f) else None


def _fill_qm(row: Dict[str, Any], suffix: str, values: Dict[str, Any]) -> None:
    for key in QM_VALUE_KEYS:
        col = QM_COLUMN_TEMPLATES[key].format(s=suffix)
        if col in row:
            row[col] = round_descriptor_value(key, values.get(key))


def _fill_surface(row: Dict[str, Any], suffix: str, values: Dict[str, Any]) -> None:
    for key in SURFACE_VALUE_KEYS:
        col = SURFACE_COLUMN_TEMPLATES[key].format(s=suffix)
        if col in row:
            row[col] = round_descriptor_value(key, values.get(key))


def _validate_geometry(geom: Any, expected_symbols: List[str]) -> Optional[Dict[str, Any]]:
    if not isinstance(geom, dict):
        return None
    gs = geom.get("symbols")
    gc = geom.get("coords")
    if not isinstance(gs, list) or not isinstance(gc, list):
        return None
    if len(gs) != len(expected_symbols) or len(gc) != len(expected_symbols):
        return None
    symbols = [str(s).capitalize() for s in gs]
    if symbols != [s.capitalize() for s in expected_symbols]:
        return None
    coords: List[List[float]] = []
    for c in gc:
        if not isinstance(c, (list, tuple)) or len(c) != 3:
            return None
        try:
            x, y, z = (float(v) for v in c)
        except (TypeError, ValueError):
            return None
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
            return None
        coords.append([x, y, z])
    return {"symbols": symbols, "coords": coords}


def _run_mopac_stage(
    cfg: RunConfig,
    job_dir: Path,
    symbols: List[str],
    coords: List[Tuple[float, float, float]],
    meta: Dict[str, Any],
    solvent: SolventConfig,
    fingerprint: str,
) -> Dict[str, Any]:
    t0 = time.monotonic()
    try:
        res = mopac.run_mopac(
            cfg.paths.mopac,
            job_dir,
            symbols,
            coords,
            meta,
            method=cfg.mopac_method,
            eps=solvent.eps,
            task=cfg.mopac_task,
            threads=cfg.mopac_threads,
            extra_keywords=cfg.mopac_keywords,
            timeout=cfg.timeout,
        )
        geom = res.get("geometry")
        if not isinstance(geom, dict):
            raise mopac.EngineError("MOPAC did not return a final geometry")
        return {
            "status": "ok",
            "fingerprint": fingerprint,
            "geometry": geom,
            "elapsed_s": round(time.monotonic() - t0, 3),
        }
    except Exception as exc:
        return {
            "status": "failed",
            "fingerprint": fingerprint,
            "error": clean_error(str(exc) or exc.__class__.__name__, 400),
            "elapsed_s": round(time.monotonic() - t0, 3),
        }


def _run_orca_stage(
    cfg: RunConfig,
    job_dir: Path,
    symbols: List[str],
    coords: List[Any],
    meta: Dict[str, Any],
    solvent: SolventConfig,
    fingerprint: str,
) -> Dict[str, Any]:
    t0 = time.monotonic()
    try:
        ncore = max(1, int(cfg.qm_threads))
        maxcore = max(300, int(cfg.qm_memory_mb) // ncore)
        res = orca.run_orca(
            cfg.paths.orca,
            job_dir,
            symbols,
            coords,
            meta,
            method=cfg.qm_method,
            basis=cfg.qm_basis,
            smd_solvent=solvent.smd,
            threads=ncore,
            memory_mb_per_core=maxcore,
            extra=cfg.qm_extra,
            timeout=cfg.timeout,
        )
        return {
            "status": "ok",
            "fingerprint": fingerprint,
            "raw": res["values"],
            "elapsed_s": round(time.monotonic() - t0, 3),
        }
    except Exception as exc:
        return {
            "status": "failed",
            "fingerprint": fingerprint,
            "error": clean_error(str(exc) or exc.__class__.__name__, 400),
            "elapsed_s": round(time.monotonic() - t0, 3),
        }


def _run_surface_stage(
    cfg: RunConfig,
    job_dir: Path,
    gbw_path: Path,
    fingerprint: str,
) -> Dict[str, Any]:
    t0 = time.monotonic()
    try:
        res = surface.run_surface(
            cfg.paths.multiwfn or "",
            cfg.paths.orca_2mkl or "",
            gbw_path,
            job_dir,
            threads=cfg.surface_threads,
            timeout=cfg.timeout,
        )
        return {
            "status": "ok",
            "fingerprint": fingerprint,
            "values": res["values"],
            "elapsed_s": round(time.monotonic() - t0, 3),
        }
    except Exception as exc:
        return {
            "status": "failed",
            "fingerprint": fingerprint,
            "error": clean_error(str(exc) or exc.__class__.__name__, 400),
            "elapsed_s": round(time.monotonic() - t0, 3),
        }


def process_molecule(
    idx: int,
    raw: Dict[str, Any],
    cfg: RunConfig,
    columns: List[str],
    qm_label: str,
) -> Dict[str, Any]:
    row = _init_row(raw, cfg, columns, qm_label)
    mol_dir = Path(cfg.work_dir) / f"{idx + 1:04d}_{safe_name(row['id'])}"

    # ---- 1. RDKit preparation -------------------------------------------------
    try:
        prep = prepare_molecule(
            raw.get("smiles"),
            charge=raw.get("charge"),
            multiplicity=raw.get("multiplicity"),
            seed=cfg.seed,
            n_conformers=cfg.conformers,
            largest_fragment=cfg.largest_fragment,
        )
    except Exception as exc:
        row["status"] = "failed"
        row["error"] = clean_error(f"preparation failed: {exc}", 400)
        row["polar_status"] = "not_run"
        row["nonpolar_status"] = "not_run"
        return row

    row["smiles_canonical"] = prep["canonical_smiles"]
    row["charge"] = prep["charge"]
    row["multiplicity"] = prep["multiplicity"]
    _fill_rdkit(row, prep["descriptors"])

    symbols: List[str] = list(prep["symbols"])
    coords: List[Tuple[float, float, float]] = [tuple(c) for c in prep["coords"]]
    try:
        mol_dir.mkdir(parents=True, exist_ok=True)
        comment = (
            f"{row['id']} | {prep['canonical_smiles']} | "
            f"charge={prep['charge']} mult={prep['multiplicity']}"
        )
        (mol_dir / "geom.xyz").write_text(format_xyz(symbols, coords, comment), encoding="utf-8")
    except OSError as exc:
        row["status"] = "failed"
        row["error"] = clean_error(f"could not write work directory: {exc}", 400)
        return row

    if _CANCEL.is_set():
        row["status"] = "failed"
        row["error"] = "interrupted"
        return row

    rdkit_geom = {
        "symbols": [s.capitalize() for s in symbols],
        "coords": [[float(x), float(y), float(z)] for x, y, z in coords],
    }
    rdkit_hash = coordinates_hash(symbols, coords)
    meta = {
        "id": row["id"],
        "charge": prep["charge"],
        "multiplicity": prep["multiplicity"],
        "electrons": prep["electrons"],
    }

    solvent_qm: Dict[str, Dict[str, Any]] = {}
    role_status: Dict[str, str] = {}

    # ---- 2. Per-solvent pipeline: MOPAC (EPS) -> ORCA SMD -> Multiwfn ---------
    for role, solvent in cfg.solvents():
        suffix = solvent.display
        solv_dir = mol_dir / safe_name(solvent.label)
        mopac_dir = solv_dir / "mopac"
        orca_dir = solv_dir / "orca"
        surf_dir = solv_dir / "surface"

        if _CANCEL.is_set():
            role_status[role] = "failed"
            row[role + "_status"] = "not_run"
            row[role + "_error"] = "interrupted"
            continue

        # ---------- MOPAC COSMO geometry optimization (EPS=...) ----------
        fp_m = _fingerprint(
            {
                "engine": "mopac",
                "schema": 2,
                "method": cfg.mopac_method,
                "eps": round(float(solvent.eps), 6),
                "task": cfg.mopac_task,
                "keywords": " ".join(cfg.mopac_keywords.split()),
                "charge": meta["charge"],
                "multiplicity": meta["multiplicity"],
                "geom": rdkit_hash,
            }
        )
        m_file = solv_dir / "mopac_result.json"
        m_res: Optional[Dict[str, Any]] = None if cfg.force else _load_cached(m_file, fp_m)
        if m_res is not None:
            geom = _validate_geometry(m_res.get("geometry"), symbols)
            if geom is None:
                m_res = None
            else:
                m_res["geometry"] = geom
        if m_res is None:
            m_res = _run_mopac_stage(cfg, mopac_dir, symbols, coords, meta, solvent, fp_m)
            g = _validate_geometry(m_res.get("geometry"), symbols) if m_res.get("status") == "ok" else None
            if m_res.get("status") == "ok" and g is None:
                m_res = {
                    "status": "failed",
                    "fingerprint": fp_m,
                    "error": "MOPAC returned an unusable geometry",
                    "elapsed_s": m_res.get("elapsed_s", 0.0),
                }
            if g is not None:
                m_res["geometry"] = g
            try:
                _write_json(m_file, m_res)
            except (OSError, ValueError):
                pass

        stage_errors: List[str] = []
        mopac_ok = m_res.get("status") == "ok"
        if not mopac_ok:
            stage_errors.append("MOPAC: " + (m_res.get("error") or "MOPAC failed"))

        # Geometry handed to ORCA: MOPAC geometry, or RDKit fallback if allowed.
        if mopac_ok:
            qm_geom = m_res["geometry"]
            geom_source = "mopac"
        elif cfg.fallback_rdkit:
            qm_geom = rdkit_geom
            geom_source = "rdkit"
        else:
            row[role + "_status"] = "failed"
            row[role + "_error"] = clean_error("; ".join(stage_errors), 500)
            role_status[role] = "failed"
            continue

        qm_symbols = list(qm_geom["symbols"])
        qm_coords = [tuple(c) for c in qm_geom["coords"]]
        qm_hash = coordinates_hash(qm_symbols, qm_coords)

        if _CANCEL.is_set():
            row[role + "_status"] = "not_run"
            row[role + "_error"] = "interrupted"
            role_status[role] = "failed"
            continue

        # ---------- ORCA SMD single point ----------
        fp_o = _fingerprint(
            {
                "engine": "orca",
                "schema": 2,
                "method": qm_label,
                "basis": " ".join(str(cfg.qm_basis).split()),
                "smd_solvent": solvent.smd,
                "charge": meta["charge"],
                "multiplicity": meta["multiplicity"],
                "geom": qm_hash,
                "extra": str(cfg.qm_extra or "").strip(),
            }
        )
        o_file = solv_dir / "orca_result.json"
        o_res: Optional[Dict[str, Any]] = None if cfg.force else _load_cached(o_file, fp_o)
        gbw_path = orca_dir / "job.gbw"
        if o_res is not None:
            raw_vals = o_res.get("raw")
            valid_raw = isinstance(raw_vals, dict) and all(
                k in raw_vals for k in ("E_Ha", "HOMO_Ha", "LUMO_Ha", "SMD_CDS_kcal_mol")
            )
            # The .gbw is needed for surface analysis; without it ORCA must rerun.
            if not valid_raw or (cfg.include_surface and not gbw_path.is_file()):
                o_res = None
        if o_res is None:
            o_res = _run_orca_stage(cfg, orca_dir, qm_symbols, qm_coords, meta, solvent, fp_o)
            try:
                _write_json(o_file, o_res)
            except (OSError, ValueError):
                pass

        orca_ok = o_res.get("status") == "ok"
        surface_ok = False
        if orca_ok:
            try:
                vals = assemble_solvent_values(o_res["raw"], legacy_softness=cfg.legacy_softness)
            except Exception as exc:
                orca_ok = False
                stage_errors.append("ORCA: " + clean_error(f"invalid parsed values: {exc}", 300))
            else:
                solvent_qm[role] = vals
                _fill_qm(row, suffix, vals)
        if not orca_ok:
            if not any(e.startswith("ORCA:") for e in stage_errors):
                stage_errors.append("ORCA: " + (o_res.get("error") or "ORCA failed"))

        # ---------- Multiwfn surface analysis (optional) ----------
        if cfg.include_surface and orca_ok:
            fp_s = _fingerprint(
                {
                    "engine": "multiwfn",
                    "schema": 2,
                    "orca_fp": fp_o,
                    "isovalue": surface.MULTIWFN_SURFACE_ISOVALUE,
                    "mapped_function": "ESP",
                    "grid_spacing": surface.MULTIWFN_SURFACE_GRID,
                }
            )
            s_file = solv_dir / "surface_result.json"
            s_res: Optional[Dict[str, Any]] = None if cfg.force else _load_cached(s_file, fp_s)
            if s_res is not None:
                sv = s_res.get("values")
                if not (isinstance(sv, dict) and all(k in sv and sv[k] is not None for k in SURFACE_VALUE_KEYS)):
                    s_res = None
            if s_res is None:
                s_res = _run_surface_stage(cfg, surf_dir, gbw_path, fp_s)
                try:
                    _write_json(s_file, s_res)
                except (OSError, ValueError):
                    pass
            if s_res.get("status") == "ok":
                surface_ok = True
                _fill_surface(row, suffix, s_res["values"])
            else:
                stage_errors.append("Multiwfn: " + (s_res.get("error") or "Multiwfn failed"))

        # ---------- Per-solvent status ----------
        surface_required = cfg.include_surface
        all_ok = mopac_ok and orca_ok and (surface_ok if surface_required else True)
        if all_ok:
            row[role + "_status"] = "ok"
            row[role + "_error"] = None
            role_status[role] = "ok"
        else:
            has_any = orca_ok  # QM values (and maybe surfaces) are present
            st = "partial" if has_any else "failed"
            row[role + "_status"] = st
            row[role + "_error"] = clean_error("; ".join(stage_errors), 600)
            role_status[role] = st

    # ---- 3. Cross-solvent Delta_E = E(nonpolar) - E(polar) ---------------------
    delta_col = DELTA_E_TEMPLATE.format(nonpolar=cfg.nonpolar.display, polar=cfg.polar.display)
    p_vals = solvent_qm.get("polar")
    n_vals = solvent_qm.get("nonpolar")
    if p_vals is not None and n_vals is not None:
        try:
            delta = float(n_vals["E_Ha"]) - float(p_vals["E_Ha"])
            row[delta_col] = round_descriptor_value("Delta_E_Ha", delta)
        except (KeyError, TypeError, ValueError):
            row[delta_col] = None

    # ---- 4. Overall row status ------------------------------------------------
    p_st = row.get("polar_status")
    n_st = row.get("nonpolar_status")
    if p_st == "ok" and n_st == "ok":
        row["status"] = "ok"
        row["error"] = None
    else:
        parts: List[str] = []
        if row.get("polar_error"):
            parts.append("Polar: " + row["polar_error"])
        if row.get("nonpolar_error"):
            parts.append("Nonpolar: " + row["nonpolar_error"])
        any_ok = p_st in ("ok", "partial") or n_st in ("ok", "partial")
        row["status"] = "partial" if any_ok else "failed"
        row["error"] = clean_error("; ".join(parts), 900) if parts else None
    return row


def run_pipeline(
    cfg: RunConfig,
    molecules: List[Dict[str, Any]],
    progress: bool = True,
) -> pd.DataFrame:
    """Run all molecules and return the final DataFrame (one row per input)."""
    columns = build_columns(cfg)
    qm_label = cfg.qm_method_label()
    Path(cfg.work_dir).mkdir(parents=True, exist_ok=True)
    _CANCEL.clear()

    total = len(molecules)
    rows: List[Optional[Dict[str, Any]]] = [None] * total
    done = 0

    def work(i: int, raw: Dict[str, Any]) -> tuple:
        try:
            return i, process_molecule(i, raw, cfg, columns, qm_label)
        except Exception as exc:  # last-resort guard: one bad row must not stop the batch
            row = _init_row(raw, cfg, columns, qm_label)
            row["status"] = "failed"
            row["error"] = clean_error(f"unexpected error: {exc}", 400)
            return i, row

    def report(row: Dict[str, Any]) -> None:
        nonlocal done
        done += 1
        if progress:
            print(
                f"[{done}/{total}] {row['id']}: status={row['status']} "
                f"(polar {row['polar_status']}, nonpolar {row['nonpolar_status']})",
                flush=True,
            )

    if cfg.jobs <= 1 or total <= 1:
        for i, raw in enumerate(molecules):
            _, row = work(i, raw)
            rows[i] = row
            report(row)
    else:
        ex = ThreadPoolExecutor(max_workers=max(1, int(cfg.jobs)))
        futures = [ex.submit(work, i, raw) for i, raw in enumerate(molecules)]
        try:
            for fut in as_completed(futures):
                i, row = fut.result()
                rows[i] = row
                report(row)
        except KeyboardInterrupt:
            # Stop queued work, kill running engines, and prevent workers from
            # starting their next stage; completed stages remain cached on disk.
            _CANCEL.set()
            for fut in futures:
                fut.cancel()
            terminate_active_processes()
            ex.shutdown(wait=False, cancel_futures=True)
            raise
        else:
            ex.shutdown(wait=True)

    df = pd.DataFrame(rows, columns=columns)

    int_cols = ["charge", "multiplicity"]
    if cfg.rdkit_descriptors:
        int_cols += ["rdkit_" + k for k in RDKIT_INT_KEYS]
    for col in int_cols:
        if col in df.columns:
            df[col] = pd.array(df[col].tolist(), dtype="Int64")
    return df
