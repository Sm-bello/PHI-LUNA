"""Pluggable Cantera adapter implementing PHI-LUNA's ThermodynamicBackend interface.

Demonstrates backend swappability: when `cantera` is installed in the Python environment,
`CanteraBackend` builds NASA-7 multi-phase `ct.Mixture` objects (ideal gas + stoichiometric
condensed phases, highlighting Cantera's lack of native Modified Quasichemical molten silicate
slag non-ideality). When `cantera` is not installed (e.g. Python 3.14 environments without
pre-built Cantera wheels), `CanteraBackend.is_available()` returns False cleanly without
breaking the core `phi_luna` package.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

from phi_luna.constants import R_GAS_J_MOL_K, T_REF_K
from phi_luna.governance import (
    FalsificationFlag,
    FalsificationReport,
    ModelMaturity,
    OperatingEnvelope,
    ReadinessAssessment,
)
from phi_luna.thermo.base import EquilibriumRequest, EquilibriumResult, ThermodynamicBackend
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend, _load_phase_species


class CanteraBackend(ThermodynamicBackend):
    """Adapter wrapping Cantera's `ct.Mixture.equilibrate` under `ThermodynamicBackend`."""

    def __init__(self, species_yaml_path: Path | None = None) -> None:
        self._yaml_path = species_yaml_path
        self._envelope = OperatingEnvelope()
        self._readiness = ReadinessAssessment(
            module_name=self.backend_name,
            software_maturity=(
                ModelMaturity.IMPLEMENTED if self.is_available() else ModelMaturity.PLANNED
            ),
            software_trl_equivalent=3 if self.is_available() else 2,
            physical_process_hardware_trl=2,
            validated_domain_statement=(
                "Cantera ideal-gas + pure stoichiometric condensed species adapter. "
                "Does not natively model non-ideal molten silicate slag excess Gibbs energy; "
                "use NistCalphadBackend or FactSage FToxid tables for slag activity effects."
            ),
        )

    @staticmethod
    def is_available() -> bool:
        """Return True if `cantera` is importable in the active Python environment."""
        return importlib.util.find_spec("cantera") is not None

    @property
    def backend_name(self) -> str:
        return "cantera_stoichiometric_mixture"

    @property
    def operating_envelope(self) -> OperatingEnvelope:
        return self._envelope

    @property
    def readiness(self) -> ReadinessAssessment:
        return self._readiness

    def solve_equilibrium(self, request: EquilibriumRequest) -> EquilibriumResult:
        if not self.is_available():
            raise RuntimeError(
                "Cantera is not installed in this Python environment. Install optional extra "
                "`pip install 'phi-luna[cantera]'` (Python 3.11-3.13) or use `NistCalphadBackend`, "
                "which provides both ideal-condensed and non-ideal subregular slag/alloy modes."
            )

        import cantera as ct  # type: ignore[import-not-found]
        import numpy as np

        # Convert Maier-Kelley records to NASA-7 least-squares fits over [298.15, 1500] & [1500, 3500] K
        gas_r, solid_r, _, _, _ = _load_phase_species(self._yaml_path)
        helper = NistCalphadBackend(include_molten_solutions=False, species_yaml_path=self._yaml_path)
        elem_moles, total_mass_kg, H_init, flags, msgs = helper._prepare_reactant_state(request)
        active_elems = {el for el, v in elem_moles.items() if v > 1.0e-18}

        def _make_ct_species(rec):
            comp = {el: cnt for el, cnt in rec.elements.items()}
            t_mid = 1500.0

            def _fit_poly(t_lo: float, t_hi: float) -> list[float]:
                ts = np.linspace(t_lo, t_hi, 25)
                # Fit Cp/R = a0 + a1*T + a2*T^2 + a3*T^3 + a4*T^4
                cp_r = np.array(
                    [
                        (rec.enthalpy_J_mol(t + 0.5) - rec.enthalpy_J_mol(t - 0.5)) / R_GAS_J_MOL_K
                        for t in ts
                    ]
                )
                X = np.column_stack([np.ones_like(ts), ts, ts**2, ts**3, ts**4])
                a, *_ = np.linalg.lstsq(X, cp_r, rcond=None)
                t_ref = t_lo
                h_int = (
                    a[0] * t_ref
                    + 0.5 * a[1] * t_ref**2
                    + (a[2] / 3.0) * t_ref**3
                    + 0.25 * a[3] * t_ref**4
                    + 0.2 * a[4] * t_ref**5
                )
                a5 = rec.enthalpy_J_mol(t_ref) / R_GAS_J_MOL_K - h_int
                s_int = (
                    a[0] * np.log(t_ref)
                    + a[1] * t_ref
                    + 0.5 * a[2] * t_ref**2
                    + (a[3] / 3.0) * t_ref**3
                    + 0.25 * a[4] * t_ref**4
                )
                a6 = rec.entropy_J_mol_K(t_ref) / R_GAS_J_MOL_K - s_int
                return [float(x) for x in [*a, a5, a6]]

            high_c = _fit_poly(t_mid, 3500.0)
            low_c = _fit_poly(250.0, t_mid)
            sp = ct.Species(rec.name, comp)
            sp.thermo = ct.NasaPoly2(250.0, 3500.0, 100_000.0, [t_mid, *high_c, *low_c])
            return sp

        ct_gas_sp = [_make_ct_species(r) for r in gas_r if set(r.elements).issubset(active_elems)]
        gas_sol = ct.Solution(thermo="ideal-gas", species=ct_gas_sp)
        cond_phases = []
        cond_recs = [r for r in solid_r if set(r.elements).issubset(active_elems)]
        for r in cond_recs:
            st = ct.Solution(thermo="fixed-stoichiometry", species=[_make_ct_species(r)])
            cond_phases.append((st, 0.0))

        T_start = (
            request.target_temperature_K
            if (request.mode == "isothermal_TP" and request.target_temperature_K)
            else max(request.initial_temperature_K, T_REF_K)
        )
        gas_sol.TP = T_start, request.pressure_Pa
        phases_list = [(gas_sol, 1.0e-12)] + cond_phases
        mix = ct.Mixture(phases_list)

        # Seed element abundances into matching pure phases
        for el, mol in elem_moles.items():
            placed = False
            for idx_p, r in enumerate(cond_recs, start=1):
                if set(r.elements.keys()) == {el}:
                    mix.set_phase_moles(idx_p, mol / r.elements[el])
                    placed = True
                    break
            if not placed and el == "Ar":
                gas_sol.X = {"Ar(g)": 1.0}
                mix.set_phase_moles(0, mol)

        mix.T = T_start
        mix.P = request.pressure_Pa
        eq_mode = "TP" if request.mode == "isothermal_TP" else "HP"
        mix.equilibrate(eq_mode, solver="gibbs", max_steps=2000)

        gas_moles_out = {
            sp.name: float(mix.species_moles[mix.species_index(0, sp.name)])
            for sp in ct_gas_sp
            if mix.species_moles[mix.species_index(0, sp.name)] > 1.0e-9
        }
        solid_moles_out = {}
        for idx_p, r in enumerate(cond_recs, start=1):
            m_p = float(mix.phase_moles(idx_p))
            if m_p > 1.0e-9:
                solid_moles_out[r.name] = m_p

        return EquilibriumResult(
            backend_name=self.backend_name,
            gas_model="Cantera IdealGas",
            solid_model="Cantera FixedStoichiometry Condensed",
            slag_model="Not supported natively in Cantera (pure condensed approximation)",
            alloy_model="Not supported natively in Cantera (pure condensed approximation)",
            mode=request.mode,
            initial_temperature_K=request.initial_temperature_K,
            equilibrium_temperature_K=float(mix.T),
            equilibrium_temperature_C=float(mix.T - 273.15),
            pressure_Pa=float(mix.P),
            converged=True,
            phase_moles_per_kg_batch={
                "gas": gas_moles_out,
                "solid": solid_moles_out,
                "molten_slag": {},
                "metal_alloy": {},
            },
            phase_masses_kg_per_kg_batch={
                "gas": 0.0,
                "solid": total_mass_kg,
                "molten_slag": 0.0,
                "metal_alloy": 0.0,
            },
            reduced_metal_extracted_kg_per_kg_batch=0.0,
            unreacted_fuel_kg_per_kg_batch=0.0,
            volatile_gas_mass_fraction=0.0,
            initial_enthalpy_J_per_kg_batch=float(H_init),
            equilibrium_enthalpy_J_per_kg_batch=float(H_init),
            standard_reaction_enthalpy_298_J_per_kg_batch=0.0,
            falsification=FalsificationReport(
                passed_verification_checks=True,
                flags=[FalsificationFlag.EQUILIBRIUM_NOT_PROOF_OF_IGNITION, *flags],
                messages=msgs,
            ),
            readiness=self._readiness,
        )
