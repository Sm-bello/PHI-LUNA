"""Provenance-tracked lunar regolith and simulant composition characterization.

Strictly preserves original reported oxide wt%, normalizes mass fractions explicitly,
separates native lunar divalent Fe2+ (FeO) from terrestrial simulant ferric Fe3+ (Fe2O3) bias,
and accounts for amorphous agglutinitic glass enthalpy offsets.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any
import yaml
from pydantic import BaseModel, Field, model_validator

from phi_luna.constants import OXIDE_STOICHIOMETRY, formula_molar_mass_kg_mol

_DEFAULT_REGOLITH_YAML = (
    Path(__file__).resolve().parents[2] / "data" / "reference" / "regolith_compositions.yaml"
)

# Reducible vs refractory ballast classification against Al/Mg metallothermic reduction
REDUCIBLE_OXIDES_AL: frozenset[str] = frozenset({"Fe2O3", "FeO", "TiO2", "SiO2", "Na2O", "K2O"})
BALLAST_OXIDES_AL: frozenset[str] = frozenset({"Al2O3", "CaO", "MgO"})


class RegolithComposition(BaseModel):
    """Provenance-aware oxide composition and elemental stoichiometry of a regolith feedstock."""

    feedstock_id: str
    name: str
    terrain_type: str
    is_simulant: bool
    source_citation: str
    doi: str = ""
    raw_oxides_wt_pct: dict[str, float]
    glass_mass_fraction: float = Field(default=0.0, ge=0.0, le=1.0)
    vitrification_enthalpy_J_per_kg_glass: float = Field(default=0.0, ge=0.0)
    notes: str = ""

    @model_validator(mode="after")
    def _validate_oxides(self) -> "RegolithComposition":
        if not self.raw_oxides_wt_pct:
            raise ValueError("raw_oxides_wt_pct cannot be empty.")
        total = 0.0
        for ox, wt in self.raw_oxides_wt_pct.items():
            if ox not in OXIDE_STOICHIOMETRY:
                raise ValueError(f"Unsupported oxide '{ox}'. Supported: {sorted(OXIDE_STOICHIOMETRY)}")
            if wt < 0.0:
                raise ValueError(f"Negative oxide wt% ({wt}) for '{ox}'.")
            total += wt
        if total <= 0.0 or total > 105.0:
            raise ValueError(f"Invalid total oxide wt% sum ({total:.2f}%). Expected (0, 105].")
        return self

    @property
    def raw_wt_pct_sum(self) -> float:
        return float(sum(self.raw_oxides_wt_pct.values()))

    @property
    def normalized_oxide_mass_fractions(self) -> dict[str, float]:
        """Normalized oxide mass fractions summing identically to 1.0."""
        s = self.raw_wt_pct_sum
        return {ox: wt / s for ox, wt in self.raw_oxides_wt_pct.items() if wt > 0.0}

    def oxide_moles_per_kg(self) -> dict[str, float]:
        """Moles of each oxide per 1.0 kg of normalized regolith."""
        moles: dict[str, float] = {}
        for ox, w_frac in self.normalized_oxide_mass_fractions.items():
            m_ox = formula_molar_mass_kg_mol(OXIDE_STOICHIOMETRY[ox])
            moles[ox] = w_frac / m_ox
        return moles

    def elemental_moles_per_kg(self) -> dict[str, float]:
        """Exact elemental moles per 1.0 kg of normalized regolith."""
        elem_moles: dict[str, float] = {}
        for ox, n_ox in self.oxide_moles_per_kg().items():
            for elem, count in OXIDE_STOICHIOMETRY[ox].items():
                elem_moles[elem] = elem_moles.get(elem, 0.0) + n_ox * float(count)
        return elem_moles

    @property
    def ferric_iron_atom_fraction(self) -> float:
        """Fraction of iron atoms in Fe3+ state (simulant artifact metric; ~0 for native lunar soil)."""
        ox_moles = self.oxide_moles_per_kg()
        n_fe3 = 2.0 * ox_moles.get("Fe2O3", 0.0)
        n_fe2 = ox_moles.get("FeO", 0.0)
        total_fe = n_fe3 + n_fe2
        return (n_fe3 / total_fe) if total_fe > 0.0 else 0.0

    @property
    def reducible_mass_fraction_aluminothermic(self) -> float:
        """Mass fraction of oxides thermodynamically reducible by Al (SiO2 + FeO + Fe2O3 + TiO2 + Na2O)."""
        return sum(
            w for ox, w in self.normalized_oxide_mass_fractions.items() if ox in REDUCIBLE_OXIDES_AL
        )

    @property
    def ballast_mass_fraction_aluminothermic(self) -> float:
        """Mass fraction of refractory ballast oxides (Al2O3 + CaO + MgO) unreactive toward Al."""
        return sum(
            w for ox, w in self.normalized_oxide_mass_fractions.items() if ox in BALLAST_OXIDES_AL
        )

    @property
    def specific_glass_enthalpy_offset_J_per_kg(self) -> float:
        """Positive excess enthalpy (J/kg regolith) stored in amorphous agglutinitic glass."""
        return self.glass_mass_fraction * self.vitrification_enthalpy_J_per_kg_glass

    def with_perturbed_oxides(self, perturbed_wt_pct: dict[str, float], suffix: str = "uq") -> "RegolithComposition":
        """Return a new validated RegolithComposition with perturbed oxide wt% (for UQ)."""
        cleaned = {k: max(0.0, float(v)) for k, v in perturbed_wt_pct.items()}
        return self.model_copy(
            update={
                "feedstock_id": f"{self.feedstock_id}_{suffix}",
                "raw_oxides_wt_pct": cleaned,
            }
        )


def _load_yaml_catalog(yaml_path: Path | None = None) -> dict[str, Any]:
    path = yaml_path or _DEFAULT_REGOLITH_YAML
    with path.open("r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def list_reference_regoliths(yaml_path: Path | None = None) -> list[str]:
    """List available provenance-documented reference regolith IDs."""
    catalog = _load_yaml_catalog(yaml_path)
    return sorted(catalog.get("compositions", {}).keys())


def load_reference_regolith(feedstock_id: str, yaml_path: Path | None = None) -> RegolithComposition:
    """Load a provenance-documented RegolithComposition by ID."""
    catalog = _load_yaml_catalog(yaml_path)
    comps = catalog.get("compositions", {})
    if feedstock_id not in comps:
        raise KeyError(
            f"Unknown feedstock_id '{feedstock_id}'. Available: {sorted(comps.keys())}"
        )
    entry = comps[feedstock_id]
    return RegolithComposition(
        feedstock_id=feedstock_id,
        name=entry["name"],
        terrain_type=entry["terrain_type"],
        is_simulant=bool(entry["is_simulant"]),
        source_citation=entry["source_citation"],
        doi=entry.get("doi", ""),
        raw_oxides_wt_pct=entry["oxides_wt_pct"],
        glass_mass_fraction=float(entry.get("glass_mass_fraction", 0.0)),
        vitrification_enthalpy_J_per_kg_glass=float(
            entry.get("vitrification_enthalpy_J_per_kg_glass", 0.0)
        ),
        notes=entry.get("notes", ""),
    )
