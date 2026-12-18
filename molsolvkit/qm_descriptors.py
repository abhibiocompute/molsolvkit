"""Descriptor definitions, column templates and unit conventions.

QM electronic descriptors are reported in Hartree (atomic units); dipole
moments in atomic units (a.u.); the SMD CDS correction in kcal/mol; the virial
ratio is dimensionless (positive, as ORCA prints it).  Molecular-surface
descriptors follow the Multiwfn summary units: ESP statistics and MPI in
kcal/mol, variances in (kcal/mol)^2, areas in Angstrom^2, volume in Bohr^3,
density in g/cm^3.

Per solvent (13 QM descriptors):
    E_Ha, HOMO_Ha, LUMO_Ha, Gap_Ha, Dipole_au, Hardness_Ha, Softness_Ha_inv,
    Electronegativity_Ha, IP_Ha, EA_Ha, Electrophilicity_Ha,
    SMD_CDS_kcal_mol, VirialRatio

Two solvents give 13 * 2 = 26, plus Delta_E = E(nonpolar) - E(polar) = 27.

Per solvent (14 surface descriptors):
    MPI, ESP_min, ESP_max, ESP_avg, ESP_avg_neg, sigma2_pos, sigma2_neg, nu,
    skew_overall, SA_nonpolar, SA_polar, Sphericity, Volume_Bohr3, Density

Two solvents give 14 * 2 = 28 surface descriptors.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional

# Value keys (without solvent suffix) in CSV order.
QM_VALUE_KEYS: List[str] = [
    "E_Ha",
    "HOMO_Ha",
    "LUMO_Ha",
    "Gap_Ha",
    "Dipole_au",
    "Hardness_Ha",
    "Softness_Ha_inv",
    "Electronegativity_Ha",
    "IP_Ha",
    "EA_Ha",
    "Electrophilicity_Ha",
    "SMD_CDS_kcal_mol",
    "VirialRatio",
]

# Column templates; {s} is replaced by the solvent display suffix (e.g. Water).
QM_COLUMN_TEMPLATES: Dict[str, str] = {
    "E_Ha": "E_{s}_Ha",
    "HOMO_Ha": "HOMO_{s}_Ha",
    "LUMO_Ha": "LUMO_{s}_Ha",
    "Gap_Ha": "Gap_{s}_Ha",
    "Dipole_au": "Dipole_{s}_au",
    "Hardness_Ha": "Hardness_{s}_Ha",
    "Softness_Ha_inv": "Softness_{s}_Ha_inv",
    "Electronegativity_Ha": "Electronegativity_{s}_Ha",
    "IP_Ha": "IP_{s}_Ha",
    "EA_Ha": "EA_{s}_Ha",
    "Electrophilicity_Ha": "Electrophilicity_{s}_Ha",
    "SMD_CDS_kcal_mol": "SMD_CDS_{s}_kcal_mol",
    "VirialRatio": "VirialRatio_{s}",
}

# Surface value keys in CSV order.
SURFACE_VALUE_KEYS: List[str] = [
    "MPI",
    "ESP_min",
    "ESP_max",
    "ESP_avg",
    "ESP_avg_neg",
    "sigma2_pos",
    "sigma2_neg",
    "nu",
    "skew_overall",
    "SA_nonpolar",
    "SA_polar",
    "Sphericity",
    "Volume_Bohr3",
    "Density",
]

SURFACE_COLUMN_TEMPLATES: Dict[str, str] = {
    "MPI": "MPI_{s}_kcal_mol",
    "ESP_min": "ESP_min_{s}_kcal_mol",
    "ESP_max": "ESP_max_{s}_kcal_mol",
    "ESP_avg": "ESP_avg_{s}_kcal_mol",
    "ESP_avg_neg": "ESP_avg_neg_{s}_kcal_mol",
    "sigma2_pos": "Sigma2_pos_{s}_kcal2_mol2",
    "sigma2_neg": "Sigma2_neg_{s}_kcal2_mol2",
    "nu": "Nu_{s}",
    "skew_overall": "Skew_overall_{s}",
    "SA_nonpolar": "SA_nonpolar_{s}_A2",
    "SA_polar": "SA_polar_{s}_A2",
    "Sphericity": "Sphericity_{s}",
    "Volume_Bohr3": "Volume_{s}_Bohr3",
    "Density": "Density_{s}_g_cm3",
}

DELTA_E_TEMPLATE = "Delta_E_{nonpolar}_minus_{polar}_Ha"


def frontier_descriptors_ha(
    homo_ha: float,
    lumo_ha: float,
    legacy_softness: bool = False,
) -> Dict[str, Optional[float]]:
    """Derive the frontier-orbital descriptors (Hartree) from HOMO/LUMO.

    Definitions (all in Hartree):
        Gap               = LUMO - HOMO
        Hardness eta      = Gap / 2
        Softness S        = 1 / (2 * eta) = 1 / Gap   (default, as in table)
                            or 1 / eta = 2 / Gap     (legacy_softness=True)
        Electronegativity = -(HOMO + LUMO) / 2
        IP                = -HOMO
        EA                = -LUMO
        Electrophilicity  = chi^2 / (2 * eta) = mu^2 / Gap
    """
    homo = float(homo_ha)
    lumo = float(lumo_ha)
    gap = lumo - homo
    eta = gap / 2.0
    mu = 0.5 * (homo + lumo)
    chi = -mu

    out: Dict[str, Optional[float]] = {
        "HOMO_Ha": homo,
        "LUMO_Ha": lumo,
        "Gap_Ha": gap,
        "Hardness_Ha": eta,
        "Softness_Ha_inv": None,
        "Electronegativity_Ha": chi,
        "IP_Ha": -homo,
        "EA_Ha": -lumo,
        "Electrophilicity_Ha": None,
    }
    if gap > 1e-12:
        out["Softness_Ha_inv"] = (2.0 / gap) if legacy_softness else (1.0 / gap)
        out["Electrophilicity_Ha"] = (mu * mu) / gap
    return out


def assemble_solvent_values(
    parsed: Dict[str, Any],
    legacy_softness: bool = False,
) -> Dict[str, Any]:
    """Combine raw ORCA-parsed values with derived descriptors for one solvent.

    ``parsed`` must contain: E_Ha, HOMO_Ha, LUMO_Ha, Dipole_au,
    SMD_CDS_kcal_mol, VirialRatio.
    """
    values: Dict[str, Any] = frontier_descriptors_ha(
        parsed["HOMO_Ha"], parsed["LUMO_Ha"], legacy_softness=legacy_softness
    )
    def _opt_float(value: Any) -> Optional[float]:
        return None if value is None else float(value)

    values["E_Ha"] = float(parsed["E_Ha"])
    values["Dipole_au"] = _opt_float(parsed.get("Dipole_au"))
    values["SMD_CDS_kcal_mol"] = float(parsed["SMD_CDS_kcal_mol"])
    values["VirialRatio"] = _opt_float(parsed.get("VirialRatio"))

    # Return keys in canonical CSV order.
    return {key: values.get(key) for key in QM_VALUE_KEYS}


def round_descriptor_value(key: str, value: Any) -> Any:
    """Round values for the final table (8 decimals for Hartree, else 6)."""
    if value is None:
        return None
    try:
        num = float(value)
    except (TypeError, ValueError):
        return value
    if num != num or num in (float("inf"), float("-inf")):
        return None
    if key.endswith("_Ha") or key.endswith("_Ha_inv"):
        return round(num, 8)
    return round(num, 6)
