"""Verification tests for regolith stoichiometry and strict mass/elemental/energy conservation."""

from __future__ import annotations

import math
import pytest

from phi_luna.constants import ATOMIC_MASS_KG_MOL
from phi_luna.regolith import list_reference_regoliths, load_reference_regolith
from phi_luna.thermo.base import EquilibriumRequest
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend


def test_all_reference_regoliths_normalize_and_conserve_element_mass() -> None:
    ids = list_reference_regoliths()
    assert len(ids) >= 7
    for fid in ids:
        reg = load_reference_regolith(fid)
        w_sum = sum(reg.normalized_oxide_mass_fractions.values())
        assert math.isclose(w_sum, 1.0, rel_tol=1.0e-14)

        # Elemental mass per 1.0 kg regolith must equal 1.0 kg to machine precision
        elem_mass = sum(
            mol * ATOMIC_MASS_KG_MOL[el] for el, mol in reg.elemental_moles_per_kg().items()
        )
        assert math.isclose(elem_mass, 1.0, rel_tol=1.0e-12), f"Mass mismatch on {fid}"


def test_apollo_native_fe2_vs_terrestrial_simulant_fe3_speciation() -> None:
    ap11 = load_reference_regolith("APOLLO_11_10084_HIGH_TI_MARE")
    ap16 = load_reference_regolith("APOLLO_16_62231_HIGHLANDS")
    jsc_ray = load_reference_regolith("JSC_1A_RAY_2010")

    assert ap11.ferric_iron_atom_fraction == 0.0
    assert ap16.ferric_iron_atom_fraction == 0.0
    assert 0.27 < jsc_ray.ferric_iron_atom_fraction < 0.30

    # Mare has substantially less refractory Al2O3+CaO+MgO ballast than Highlands
    assert ap11.ballast_mass_fraction_aluminothermic < 0.35
    assert ap16.ballast_mass_fraction_aluminothermic > 0.48


@pytest.mark.parametrize(
    ("feedstock_id", "reducer", "fuel_wt_pct", "pressure_Pa", "t0_K"),
    [
        ("APOLLO_11_10084_HIGH_TI_MARE", "Al", 20.0, 101_325.0, 298.15),
        ("APOLLO_11_10084_HIGH_TI_MARE", "Al", 20.0, 101_325.0, 800.0),
        ("APOLLO_16_62231_HIGHLANDS", "Al", 18.0, 1000.0, 298.15),
        ("JSC_1A_SHAFIROVICH_2011", "Mg", 26.0, 101_325.0, 298.15),
        ("MARE_ILMENITE_ENRICHED_60", "Al", 22.0, 10.0, 298.15),
        ("LMS_1_EXOLITH_MARE", "Mg", 20.0, 1.0e-3, 298.15),
    ],
)
def test_equilibrium_conservation_closure_across_terrains_and_pressures(
    feedstock_id: str,
    reducer: str,
    fuel_wt_pct: float,
    pressure_Pa: float,
    t0_K: float,
) -> None:
    reg = load_reference_regolith(feedstock_id)
    backend = NistCalphadBackend()
    res = backend.solve_equilibrium(
        EquilibriumRequest(
            regolith=reg,
            reducer=reducer,  # type: ignore[arg-type]
            fuel_wt_pct=fuel_wt_pct,
            pressure_Pa=pressure_Pa,
            initial_temperature_K=t0_K,
        )
    )
    assert res.converged is True
    assert res.falsification.passed_verification_checks is True
    assert res.falsification.mass_residual_rel < 1.0e-10
    assert res.falsification.elemental_residual_rel < 1.0e-9
    assert res.falsification.energy_residual_rel < 1.0e-5
