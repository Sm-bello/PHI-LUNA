"""SI physical constants and atomic masses (CODATA 2018 / IUPAC)."""

from __future__ import annotations

R_GAS_J_MOL_K: float = 8.314462618
P_STD_PA: float = 100_000.0
T_REF_K: float = 298.15
STEFAN_BOLTZMANN_W_M2_K4: float = 5.670374419e-8
G_EARTH_M_S2: float = 9.80665
G_MOON_M_S2: float = 1.625
J_PER_WH: float = 3600.0
J_PER_MJ: float = 1_000_000.0

ATOMIC_MASS_KG_MOL: dict[str, float] = {
    "O": 0.015999,
    "Si": 0.0280855,
    "Ti": 0.047867,
    "Al": 0.026981538,
    "Fe": 0.055845,
    "Mg": 0.024305,
    "Ca": 0.040078,
    "Na": 0.02298977,
    "K": 0.0390983,
    "Ar": 0.039948,
}

OXIDE_STOICHIOMETRY: dict[str, dict[str, int]] = {
    "SiO2": {"Si": 1, "O": 2},
    "TiO2": {"Ti": 1, "O": 2},
    "Al2O3": {"Al": 2, "O": 3},
    "Fe2O3": {"Fe": 2, "O": 3},
    "FeO": {"Fe": 1, "O": 1},
    "MgO": {"Mg": 1, "O": 1},
    "CaO": {"Ca": 1, "O": 1},
    "Na2O": {"Na": 2, "O": 1},
    "K2O": {"K": 2, "O": 1},
}


def formula_molar_mass_kg_mol(elements: dict[str, int | float]) -> float:
    """Compute molar mass in kg/mol from an elemental stoichiometry map."""
    total = 0.0
    for elem, count in elements.items():
        if elem not in ATOMIC_MASS_KG_MOL:
            raise ValueError(f"Unsupported element '{elem}' in stoichiometry.")
        total += ATOMIC_MASS_KG_MOL[elem] * float(count)
    return total
