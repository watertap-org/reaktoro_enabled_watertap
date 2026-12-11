#################################################################################
# WaterTAP Copyright (c) 2020-2026, The Regents of the University of California,
# through Lawrence Berkeley National Laboratory, Oak Ridge National Laboratory,
# National Laboratory of the Rockies, and National Energy Technology
# Laboratory (subject to receipt of any required approvals from the U.S. Dept.
# of Energy). All rights reserved.
#
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license
# information, respectively. These files are also available online at the URL
# "https://https://github.com/watertap-org/reaktoro_enabled_watertap"
#################################################################################

"""Minimal extension of WaterTAP MCAS property package that adds seawater correlations
(Sharqawy et al. 2010, as used in WaterTAP seawater_prop_pack) for:
    - osmotic pressure (osmotic_pressure_calculation=OsmoticPressureCalculation.seawater)
    - dynamic viscosity (viscosity_calculation=ViscosityCalculation.seawater)
Density already supports seawater correlation in MCAS (DensityCalculation.seawater).

Correlations use TDS = sum of all solutes, so for seawater like composition the
properties match WaterTAP seawater property package:
    pressure_osm = osm_coeff(S, T) * m_TDS * dens_mass_solvent * R * T
    m_TDS = (TDS mass / water mass) / mw_TDS, mw_TDS = 31.4038218 g/mol (mean
    sea salt particle weight, so m_TDS is total particle molality)
    visc_d = mu_w(T) * (1 + A(T) * S + B(T) * S**2)
where S is TDS mass fraction.

Defaults (ideal osmotic pressure, constant viscosity) are same as WaterTAP MCAS, so this
package is a drop in replacement.
"""

from enum import Enum, auto

from pyomo.environ import Var, Param, Constraint, Reals, value, units as pyunits
from pyomo.common.config import ConfigValue, In
from idaes.core import declare_process_block_class
from idaes.core.base.components import Solvent  # noqa # pylint: disable=unused-import
import idaes.core.util.scaling as iscale
from idaes.core.util.constants import Constants

from watertap.property_models.multicomp_aq_sol_prop_pack import (
    MCASParameterData,
    MCASStateBlockData,
    _MCASStateBlock,
    ActivityCoefficientModel,  # noqa # pylint: disable=unused-import
    DensityCalculation,  # noqa # pylint: disable=unused-import
    MaterialFlowBasis,  # noqa # pylint: disable=unused-import
)

__author__ = "Alexander V. Dudchenko"


class OsmoticPressureCalculation(Enum):
    ideal = auto()  # van't Hoff, WaterTAP MCAS default
    seawater = auto()  # Sharqawy osmotic coefficient on TDS


class ViscosityCalculation(Enum):
    constant = auto()  # constant visc_d_phase param, WaterTAP MCAS default
    seawater = auto()  # Sharqawy correlation on TDS


@declare_process_block_class("MCASParameterBlock")
class ReaktoroMCASParameterData(MCASParameterData):
    CONFIG = MCASParameterData.CONFIG()
    CONFIG.declare(
        "osmotic_pressure_calculation",
        ConfigValue(
            default=OsmoticPressureCalculation.ideal,
            domain=In(OsmoticPressureCalculation),
            description="Osmotic pressure calculation",
            doc="""
            ideal - van't Hoff (WaterTAP MCAS default)
            seawater - seawater osmotic coefficient (Sharqawy et al. 2010) based on TDS
            """,
        ),
    )
    CONFIG.declare(
        "viscosity_calculation",
        ConfigValue(
            default=ViscosityCalculation.constant,
            domain=In(ViscosityCalculation),
            description="Dynamic viscosity calculation",
            doc="""
            constant - constant viscosity (WaterTAP MCAS default)
            seawater - seawater viscosity (Sharqawy et al. 2010) based on TDS
            """,
        ),
    )

    def build(self):
        super().build()
        self._state_block_class = MCASStateBlock
        t_inv_units = pyunits.K**-1
        if (
            self.config.osmotic_pressure_calculation
            == OsmoticPressureCalculation.seawater
        ):
            # molecular weight of TDS is taken as the average atomic weight of sea salt
            # as in WaterTAP seawater_prop_pack
            self.mw_TDS_seawater = Param(
                initialize=31.4038218e-3,
                units=pyunits.kg / pyunits.mol,
                doc="Molecular weight of sea salt (TDS)",
            )
            # osmotic coefficient parameters, 0-200 C, 0-120 g/kg
            # eq. 49 in Sharqawy et al. (2010)
            osm_params = {
                1: (8.9453e-1, pyunits.dimensionless),
                2: (4.1561e-4, t_inv_units),
                3: (-4.6262e-6, t_inv_units**2),
                4: (2.2211e-11, t_inv_units**4),
                5: (-1.1445e-1, pyunits.dimensionless),
                6: (-1.4783e-3, t_inv_units),
                7: (-1.3526e-8, t_inv_units**3),
                8: (7.0132, pyunits.dimensionless),
                9: (5.696e-2, t_inv_units),
                10: (-2.8624e-4, t_inv_units**2),
            }
            for i, (val, units) in osm_params.items():
                self.add_component(
                    f"osm_coeff_param_{i}",
                    Var(
                        within=Reals,
                        initialize=val,
                        units=units,
                        doc=f"Osmotic coefficient parameter {i}",
                    ),
                )
                getattr(self, f"osm_coeff_param_{i}").fix()
        if self.config.viscosity_calculation == ViscosityCalculation.seawater:
            visc_d_units = pyunits.Pa * pyunits.s
            # dynamic viscosity parameters, 0-180 C, 0-150 g/kg
            # eq. 22 and 23 in Sharqawy et al. (2010)
            visc_params = {
                "muw_A": (4.2844e-5, visc_d_units),
                "muw_B": (0.157, t_inv_units**2 * visc_d_units**-1),
                "muw_C": (64.993, pyunits.K),
                "muw_D": (91.296, visc_d_units**-1),
                "A_1": (1.541, pyunits.dimensionless),
                "A_2": (1.998e-2, t_inv_units),
                "A_3": (-9.52e-5, t_inv_units**2),
                "B_1": (7.974, pyunits.dimensionless),
                "B_2": (-7.561e-2, t_inv_units),
                "B_3": (4.724e-4, t_inv_units**2),
            }
            for name, (val, units) in visc_params.items():
                self.add_component(
                    f"visc_d_param_{name}",
                    Var(
                        within=Reals,
                        initialize=val,
                        units=units,
                        doc=f"Dynamic viscosity parameter {name}",
                    ),
                )
                getattr(self, f"visc_d_param_{name}").fix()


@declare_process_block_class("MCASStateBlock", block_class=_MCASStateBlock)
class ReaktoroMCASStateBlockData(MCASStateBlockData):
    def _tds_mass_frac(self, p="Liq"):
        return sum(self.mass_frac_phase_comp[p, j] for j in self.params.solute_set)

    def _pressure_osm_phase(self):
        if (
            self.params.config.osmotic_pressure_calculation
            != OsmoticPressureCalculation.seawater
        ):
            return super()._pressure_osm_phase()
        self.osm_coeff = Var(
            initialize=1,
            bounds=(0.0, 10),
            units=pyunits.dimensionless,
            doc="Seawater osmotic coefficient",
        )

        # Sharqawy et al. (2010), eq. 49, 0-200 C, 0-120 g/kg
        def rule_osm_coeff(b):
            s = b._tds_mass_frac()
            t = b.temperature - 273.15 * pyunits.K
            prm = b.params
            return b.osm_coeff == (
                prm.osm_coeff_param_1
                + prm.osm_coeff_param_2 * t
                + prm.osm_coeff_param_3 * t**2
                + prm.osm_coeff_param_4 * t**4
                + prm.osm_coeff_param_5 * s
                + prm.osm_coeff_param_6 * s * t
                + prm.osm_coeff_param_7 * s * t**3
                + prm.osm_coeff_param_8 * s**2
                + prm.osm_coeff_param_9 * s**2 * t
                + prm.osm_coeff_param_10 * s**2 * t**2
            )

        self.eq_osm_coeff = Constraint(rule=rule_osm_coeff)

        self.pressure_osm_phase = Var(
            self.params.phase_list,
            initialize=1e6,
            bounds=(0, None),
            units=pyunits.Pa,
            doc="Seawater osmotic pressure",
        )

        # Nayar et al. (2016), eq. 48, with TDS molality based on sea salt mw
        def rule_pressure_osm_phase(b, p):
            molality_tds = (
                b._tds_mass_frac(p)
                / b.mass_frac_phase_comp[p, "H2O"]
                / b.params.mw_TDS_seawater
            )
            return (
                b.pressure_osm_phase[p]
                == b.osm_coeff
                * molality_tds
                * b.dens_mass_solvent
                * Constants.gas_constant
                * b.temperature
            )

        self.eq_pressure_osm_phase = Constraint(
            self.params.phase_list, rule=rule_pressure_osm_phase
        )

    def _visc_d_phase(self):
        if self.params.config.viscosity_calculation != ViscosityCalculation.seawater:
            return super()._visc_d_phase()
        self.visc_d_phase = Var(
            self.params.phase_list,
            initialize=1e-3,
            bounds=(0.0, 1),
            units=pyunits.Pa * pyunits.s,
            doc="Seawater dynamic viscosity",
        )

        # Sharqawy et al. (2010), eq. 22 and 23, 0-180 C, 0-150 g/kg
        def rule_visc_d_phase(b, p):
            t = b.temperature - 273.15 * pyunits.K
            s = b._tds_mass_frac(p)
            prm = b.params
            mu_w = (
                prm.visc_d_param_muw_A
                + (
                    prm.visc_d_param_muw_B * (t + prm.visc_d_param_muw_C) ** 2
                    - prm.visc_d_param_muw_D
                )
                ** -1
            )
            A = (
                prm.visc_d_param_A_1
                + prm.visc_d_param_A_2 * t
                + prm.visc_d_param_A_3 * t**2
            )
            B = (
                prm.visc_d_param_B_1
                + prm.visc_d_param_B_2 * t
                + prm.visc_d_param_B_3 * t**2
            )
            return b.visc_d_phase[p] == mu_w * (1 + A * s + B * s**2)

        self.eq_visc_d_phase = Constraint(
            self.params.phase_list, rule=rule_visc_d_phase
        )

    def calculate_scaling_factors(self):
        if self.is_property_constructed("osm_coeff"):
            if iscale.get_scaling_factor(self.osm_coeff) is None:
                iscale.set_scaling_factor(self.osm_coeff, 1)
            # MCAS scales osmotic pressure from conc_mol_phase_comp, which seawater
            # correlation does not need, so estimate it from TDS mass fraction
            # pi ~ (S / mw_TDS) * 1000 kg/m3 * R * T
            if iscale.get_scaling_factor(self.pressure_osm_phase) is None:
                sf_mass_frac_tds = (
                    sum(
                        iscale.get_scaling_factor(
                            self.mass_frac_phase_comp["Liq", j], default=1e2
                        )
                        ** -1
                        for j in self.params.solute_set
                    )
                ) ** -1
                sf_temp = iscale.get_scaling_factor(self.temperature, default=1e-2)
                sf = (
                    sf_mass_frac_tds
                    * value(self.params.mw_TDS_seawater)
                    / 1e3
                    * value(1 / Constants.gas_constant)
                    * sf_temp
                )
                iscale.set_scaling_factor(self.pressure_osm_phase, sf)
        if self.is_property_constructed("visc_d_phase") and isinstance(
            self.visc_d_phase, Var
        ):
            for v in self.visc_d_phase.values():
                if iscale.get_scaling_factor(v) is None:
                    iscale.set_scaling_factor(v, 1e3)
        super().calculate_scaling_factors()
        if self.is_property_constructed("osm_coeff"):
            iscale.constraint_scaling_transform(self.eq_osm_coeff, 1)
