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

"""Multi-component RO unit, RO model runs directly on the MCAS property package.

Each ion has its own B value and concentration polarization, and charge neutrality is
enforced at every node (permeate and membrane interface) with a naive charge balance on
user selected ion (or cation/anion pair), see ReverseOsmosis1DMCAS.

Speciation is tracked with apparent species (elemental basis) + pH, RO gives true
elemental composition at the membrane interface but no model of how true species
(e.g. CO2) change across the feed channel, so two modes are provided for scaling at the
membrane interface in final node (config interface_speciation):
    - 'water_removal' (default): reaktoro input is feed composition minus ions
      transported through the membrane (at feed water and feed pH), which is then
      concentrated by removing water to match interface TDS (reproduces prior TDS
      based approach while accounting for transport of each ion), reaktoro computes
      interface pH
    - 'constant_pH': no pH change across feed channel, scaling is computed from
      apparent interface composition at feed pH (and pE)

For seawater osmotic pressure, viscosity and density use MCASParameterBlock from
reaktoro_enabled_watertap.property_models.multicomp_aq_sol_prop_pack with
osmotic_pressure_calculation, viscosity_calculation, and density_calculation set to
seawater.
"""

import re

from reaktoro_enabled_watertap.utils.watertap_flowsheet_block import (
    WaterTapFlowsheetBlockData,
)
from reaktoro_enabled_watertap.unit_models.multi_comp_pump_unit import (
    MultiCompPumpUnit,
    MultiCompPumpUnitData,
)
from reaktoro_enabled_watertap.unit_models.multi_comp_erd_unit import (
    MultiCompERDUnit,
    MultiCompERDUnitData,
)
from reaktoro_enabled_watertap.unit_models.core.reverse_osmosis_1D_mcas import (
    ReverseOsmosis1DMCAS,
)
from reaktoro_enabled_watertap.utils.reaktoro_utils import (
    ReaktoroOptionsContainer,
)
from reaktoro_enabled_watertap.utils import scale_utils as scu

from idaes.core.util.initialization import propagate_state
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.core.util.exceptions import ConfigurationError
from idaes.core import declare_process_block_class, UnitModelCostingBlock
import idaes.core.util.scaling as iscale

from pyomo.environ import (
    Var,
    Param,
    value,
    Constraint,
    Expression,
    Objective,
    units as pyunits,
)
from pyomo.common.config import ConfigValue
from pyomo.network import Arc
from pyomo.util.calc_var_value import calculate_variable_from_constraint

from watertap.unit_models.reverse_osmosis_1D import (
    ConcentrationPolarizationType,
    MassTransferCoefficient,
    PressureChangeType,
)

from reaktoro_pse.reaktoro_block import ReaktoroBlock

__author__ = "Alexander V. Dudchenko"

# default solute permeability, matches previous TDS based RO model
DEFAULT_B_COMP = 0.126 * pyunits.L / pyunits.m**2 / pyunits.hr
DEFAULT_A_COMP = 1.51 * pyunits.L / pyunits.m**2 / pyunits.hr / pyunits.bar


def get_ion_elements(ion):
    """returns element composition of MCAS ion name, e.g. 'SO4_2-' -> {'S':1,'O':4}"""
    formula = ion.split("_")[0]
    elements = {}
    matched = ""
    for element, count in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        elements[element] = elements.get(element, 0) + (int(count) if count else 1)
        matched += element + count
    if matched != formula or not elements:
        raise ValueError(f"Could not get element composition for ion {ion}")
    return elements


@declare_process_block_class("MultiCompROUnit")
class MultiCompROUnitData(WaterTapFlowsheetBlockData):
    CONFIG = WaterTapFlowsheetBlockData.CONFIG()
    CONFIG.declare(
        "B_comp",
        ConfigValue(
            default=None,
            domain=dict,
            description="Solute permeability for each ion",
            doc="""
            Dict of solute permeability per ion {'Na_+': 0.1 * pyunits.L / pyunits.m**2 / pyunits.hr},
            values can be pyomo quantities with units or floats in m/s.
            Ions not provided use default of 0.126 LMH.
            B for charge balancing ion(s) is used as initial guess (single ion mode), or
            as base value that is corrected to reach charge neutrality (pair mode).
            """,
        ),
    )
    CONFIG.declare(
        "charge_balance",
        ConfigValue(
            default=None,
            domain=dict,
            description="Ion(s) used to enforce charge neutrality at each RO node",
            doc="""
            Options:
                {'ion': 'Cl_-'} - single ion, its B at each node is adjusted to reach neutral permeate
                {'cation': 'Na_+', 'anion': 'Cl_-', 'ratio': 1} - pair of ions share the charge
                    correction, ratio is cation/anion share of the charge correction
            If None, will use {'ion': 'Cl_-'}
            """,
        ),
    )
    CONFIG.declare(
        "minimum_tds_rejection",
        ConfigValue(
            default=0.98,
            description="Minimum TDS rejection during optimization",
            doc="""
            Minimum TDS rejection enforced when set_optimization_operation is called
            """,
        ),
    )
    CONFIG.declare(
        "selected_scalants",
        ConfigValue(
            default={"Calcite": 1, "Gypsum": 1},
            description="Dict of scalants to track",
            doc="""
            Defines which scalants to track, and their maximum potential during optimization.
            Provide a dictionary with following structure:
            {'Scalant': maximum scaling potential}
            if add_reaktoro_chemistry == True:
                Will add maximum_scaling_potential variable, and use int eq_maximum_scaling_potential constraint to define scaling limits
                The eq_maximum_scaling_potential is deactivated until set_optimization_operation is called.
            """,
        ),
    )
    CONFIG.declare(
        "add_reaktoro_chemistry",
        ConfigValue(
            default=True,
            description="To use Reaktoro-PSE for estimating scaling potential",
            doc="""
            If True, builds a reaktoro block and uses it to calculate scaling potential at membrane water interface in
            final RO node, if use_interfacecomp_for_effluent_pH or use_bulkcomp_for_effluent_pH is True, it will be used to compute pH as well
            """,
        ),
    )
    CONFIG.declare(
        "interface_speciation",
        ConfigValue(
            default="water_removal",
            domain=str,
            description="How speciation at membrane interface is computed",
            doc="""
            'water_removal' (default) - speciates feed minus ions transported
                through membrane at feed pH, then removes water to match interface
                TDS, reaktoro computes interface pH
            'constant_pH' - assumes no pH change across feed channel, uses apparent
                interface composition at feed pH (and pE) to compute scaling
            """,
        ),
    )
    CONFIG.declare(
        "use_interfacecomp_for_effluent_pH",
        ConfigValue(
            default=False,
            description="Use interface pH as effluent pH",
            doc="""
            If True, uses pH computed at membrane interface in final node as retentate pH.
            """,
        ),
    )
    CONFIG.declare(
        "use_bulkcomp_for_effluent_pH",
        ConfigValue(
            default=False,
            description="Builds a separate reaktoro block for estimating effluent pH and pE if applicable",
            doc="""
            If True, builds a second reaktoro block just for estimating effluent pH based on bulk composition of feed in final node.
            This will provide a more accurate estimation of pH especially for system operating with high concentration polarization.
            """,
        ),
    )
    CONFIG.declare(
        "reaktoro_options",
        ConfigValue(
            default=None,
            description="User options for configuring Reaktoro-PSE provided as a dict",
            doc="""
            User can provide additional reaktoro options, or override defaults provided by ReaktoroOptionsContainer class
            """,
        ),
    )
    CONFIG.declare(
        "ro_options_dict",
        ConfigValue(
            default=None,
            description="Options for RO, will override the defaults",
            doc="""
            Provide dict with options to change defaults in RO model,
            {'has_pressure_change:True} etc.
            This will update default dictionary.
            """,
        ),
    )
    CONFIG.declare(
        "build_monotonic_cp_constraint",
        ConfigValue(
            default=True,
            description="Defines if monotonic concentration polarization constraint is added",
            doc="""
                   Builds a monotonic concentration polarization constraint (on interface TDS) to ensure CP is always
                   highest at the end of the module, this alow construction of a single Reaktoro block for monitoring
                   scaling, if its not built during optimization model might design system to operate with maximum CP
                   in middle of the module or way from where Reaktoro gets its composition information""",
        ),
    )
    CONFIG.declare(
        "add_alkalinity",
        ConfigValue(
            default=False,
            description="Defines if to add alkalinity to Reaktoro output",
            doc="""
                Defines if to add alkalinity to Reaktoro output, this will use Reaktoro to calculate alkalinity
            """,
        ),
    )
    CONFIG.declare(
        "track_pE",
        ConfigValue(
            default=False,
            description="if pE should be tracked in the model",
            doc="""
                    Providing True will add pE variable to the model and track it
            """,
        ),
    )
    CONFIG.declare(
        "target_water_flux",
        ConfigValue(
            default=15,
            description="Target water flux for RO stage during initialization",
            doc="""
            Sets a water flux for RO stage during initialization
            """,
        ),
    )
    CONFIG.declare(
        "target_recovery",
        ConfigValue(
            default=0.25,
            description="Target recovery for RO stage during initialization",
            doc="""
            Sets a target recovery for RO stage during initialization
            """,
        ),
    )
    CONFIG.declare(
        "target_inlet_velocity",
        ConfigValue(
            default=0.15,
            description="Target inlet velocity for RO stage during initialization",
            doc="""
            Sets a target inlet velocity for RO stage during initialization
            """,
        ),
    )
    CONFIG.declare(
        "add_feed_pump",
        ConfigValue(
            default=False,
            description="Whether to include a feed pump in the RO stage",
            doc="""
            If True, a feed pump will be included in the RO stage
            """,
        ),
    )
    CONFIG.declare("pump_options", MultiCompPumpUnitData.CONFIG())
    CONFIG.declare("ERD_options", MultiCompERDUnitData.CONFIG())
    CONFIG.declare(
        "add_erd",
        ConfigValue(
            default=False,
            description="Whether to include an energy recovery device (ERD) in the RO stage",
            doc="""
            If True, an energy recovery device will be included in the RO stage
            """,
        ),
    )

    def build(self):
        super().build()
        self.solutes = list(self.config.default_property_package.solute_set)
        self.B_comp_values = self.get_B_comp_values()
        self.ro_unit = ReverseOsmosis1DMCAS(**self.get_ro_options())
        self.first_node = self.ro_unit.length_domain.first()
        self.last_node = self.ro_unit.length_domain.last()

        if self.config.default_costing_package is not None:
            self.ro_unit.costing = UnitModelCostingBlock(
                flowsheet_costing_block=self.config.default_costing_package,
                **self.config.default_costing_package_kwargs,
            )
        self.feed_pH = Var(initialize=7, bounds=(0, 13), units=pyunits.dimensionless)
        self.retentate_pH = Var(
            initialize=7, bounds=(0, 13), units=pyunits.dimensionless
        )
        self.product_pH = Var(initialize=7, bounds=(0, 13), units=pyunits.dimensionless)
        self.ro_interface_pH = Var(
            initialize=7, bounds=(0, 13), units=pyunits.dimensionless
        )
        feed_vars = {"pH": self.feed_pH}
        retentate_vars = {"pH": self.retentate_pH}
        product_vars = {"pH": self.product_pH}

        if self.config.track_pE:
            for name in ["feed_pE", "retentate_pE", "product_pE", "ro_interface_pE"]:
                self.add_component(
                    name,
                    Var(initialize=0, units=pyunits.dimensionless, bounds=(None, None)),
                )
            feed_vars["pE"] = self.feed_pE
            retentate_vars["pE"] = self.retentate_pE
            product_vars["pE"] = self.product_pE

        if self.config.add_feed_pump:
            self.pump = MultiCompPumpUnit(
                default_property_package=self.config.default_property_package,
                default_costing_package=self.config.default_costing_package,
                default_costing_package_kwargs=self.config.pump_options.default_costing_package_kwargs,
                track_pH=False,
                track_pE=False,
                initialization_pressure=self.config.pump_options.initialization_pressure,
                osmotic_over_pressure=self.config.pump_options.osmotic_over_pressure,
                osmotic_pressure_offset=self.config.pump_options.osmotic_pressure_offset,
                maximum_pressure=self.config.pump_options.maximum_pressure,
                pump_efficiency=self.config.pump_options.pump_efficiency,
            )
            self.pump_to_ro = Arc(
                source=self.pump.pump.outlet, destination=self.ro_unit.inlet
            )
            self.register_port("feed", self.pump.pump.inlet, feed_vars)
        else:
            self.register_port("feed", self.ro_unit.inlet, feed_vars)
        if self.config.add_erd:
            self.ERD = MultiCompERDUnit(
                default_property_package=self.config.default_property_package,
                default_costing_package=self.config.default_costing_package,
                default_costing_package_kwargs=self.config.ERD_options.default_costing_package_kwargs,
                track_pH=False,
                track_pE=False,
                erd_efficiency=self.config.ERD_options.erd_efficiency,
            )
            self.ro_to_erd = Arc(
                source=self.ro_unit.retentate, destination=self.ERD.ERD.inlet
            )
            self.register_port("retentate", self.ERD.ERD.outlet, retentate_vars)
        else:
            self.register_port("retentate", self.ro_unit.retentate, retentate_vars)
        self.register_port("product", self.ro_unit.permeate, product_vars)

        self.build_tds_expressions()
        if self.config.build_monotonic_cp_constraint:
            self.build_monotonic_cp_constraint()

        if self.config.add_reaktoro_chemistry:
            self.build_scaling_constraints()
            self.add_reaktoro_chemistry()
        if (
            self.config.use_interfacecomp_for_effluent_pH == False
            and self.config.use_bulkcomp_for_effluent_pH == False
            or self.config.add_reaktoro_chemistry == False
        ):
            self.add_retentate_ph_pe_constraint()
        self.add_permeate_ph_pe_constraint()

    # ------------------------------------------------------------------
    # configuration
    def get_B_comp_values(self):
        """returns B value (m/s) for each solute, using defaults for ions not provided"""
        default = value(pyunits.convert(DEFAULT_B_COMP, to_units=pyunits.m / pyunits.s))
        B_values = {j: default for j in self.solutes}
        if self.config.B_comp is not None:
            for ion, B in self.config.B_comp.items():
                if ion not in B_values:
                    raise ValueError(
                        f"{self.name} B_comp ion {ion} is not in solute set {self.solutes}"
                    )
                if not isinstance(B, (int, float)):
                    B = pyunits.convert(B, to_units=pyunits.m / pyunits.s)
                B_values[ion] = value(B)
        return B_values

    def get_charge_balance(self):
        """returns charge balance config for RO, defaults to Cl_- as balancing ion"""
        if self.config.charge_balance is not None:
            return self.config.charge_balance
        if "Cl_-" in self.solutes:
            return {"ion": "Cl_-"}
        raise ConfigurationError(
            f"{self.name} Cl_- is not in solute set, please provide charge_balance option"
        )

    def get_ro_options(self):
        """defines ro defaults and overrides them with user config options if provided"""
        default_ro_dict = {
            "property_package": self.config.default_property_package,
            "has_pressure_change": True,
            "pressure_change_type": PressureChangeType.calculated,
            "mass_transfer_coefficient": MassTransferCoefficient.calculated,
            "concentration_polarization_type": ConcentrationPolarizationType.calculated,
            "transformation_scheme": "BACKWARD",
            "transformation_method": "dae.finite_difference",
            "finite_elements": 10,
            "charge_balance": self.get_charge_balance(),
        }
        if self.config.ro_options_dict is not None:
            default_ro_dict.update(self.config.ro_options_dict)
        return default_ro_dict

    # ------------------------------------------------------------------
    # model
    def _tds(self, state):
        return sum(state.conc_mass_phase_comp["Liq", j] for j in self.solutes)

    def build_tds_expressions(self):
        """builds TDS expressions for feed, retentate, permeate and interface, and
        TDS rejection (with optional minimum rejection constraint)"""
        ro = self.ro_unit
        self.feed_tds = Expression(
            expr=self._tds(ro.feed_side.properties[0, self.first_node])
        )
        self.retentate_tds = Expression(
            expr=self._tds(ro.feed_side.properties[0, self.last_node])
        )
        self.product_tds = Expression(expr=self._tds(ro.mixed_permeate[0]))

        @self.Expression(ro.difference_elements)
        def interface_tds(b, x):
            return b._tds(ro.feed_side.properties_interface[0, x])

        self.tds_rejection = Expression(expr=1 - self.product_tds / self.feed_tds)
        self.minimum_tds_rejection = Param(
            initialize=self.config.minimum_tds_rejection,
            mutable=True,
            units=pyunits.dimensionless,
        )
        self.eq_minimum_tds_rejection = Constraint(
            expr=self.tds_rejection >= self.minimum_tds_rejection
        )
        self.eq_minimum_tds_rejection.deactivate()

    def build_monotonic_cp_constraint(self):
        """builds monotone concentration polarization constraint on interface TDS"""
        domain = list(self.ro_unit.difference_elements)
        norm = self.interface_tds[domain[0]]

        @self.ro_unit.Constraint(range(len(domain) - 1))
        def monotone_cp_constraint(fs, d):
            return (
                self.interface_tds[domain[d]] / norm
                <= self.interface_tds[domain[d + 1]] / norm
            )

    def add_retentate_ph_pe_constraint(self):
        """adds retentate pH constraint"""
        self.eq_retentate_pH = Constraint(expr=self.retentate_pH == self.feed_pH)
        if self.config.track_pE:
            self.eq_retentate_pE = Constraint(expr=self.retentate_pE == self.feed_pE)

    def add_permeate_ph_pe_constraint(self):
        """adds permeate pH constraint, which we assume is average of feed and retentate"""
        self.eq_product_pH = Constraint(
            expr=self.product_pH == 0.5 * self.feed_pH + 0.5 * self.retentate_pH
        )
        if self.config.track_pE:
            self.eq_product_pE = Constraint(
                expr=self.product_pE == 0.5 * self.feed_pE + 0.5 * self.retentate_pE
            )

    def build_scaling_constraints(self):
        """builds scaling constraints"""
        self.ro_unit.scaling_tendency = Var(
            list(self.config.selected_scalants.keys()),
            initialize=1,
            units=pyunits.dimensionless,
        )

        self.ro_unit.maximum_scaling_tendency = Var(
            list(self.config.selected_scalants.keys()),
            initialize=lambda blk, idx: self.config.selected_scalants[idx],
            units=pyunits.dimensionless,
        )
        self.ro_unit.maximum_scaling_tendency.fix()

        @self.ro_unit.Constraint(list(self.config.selected_scalants.keys()))
        def eq_max_scaling_tendency(blk, scalant):
            return (
                blk.scaling_tendency[scalant] <= blk.maximum_scaling_tendency[scalant]
            )

        self.deactivate_scaling_constraints()

    def activate_scaling_constraints(self):
        """activates scaling constraints"""
        if self.config.add_reaktoro_chemistry:
            for scalant in self.config.selected_scalants.keys():
                self.ro_unit.eq_max_scaling_tendency[scalant].activate()
                self.ro_unit.scaling_tendency[scalant].unfix()
                self.ro_unit.maximum_scaling_tendency[scalant].fix()

    def deactivate_scaling_constraints(self):
        """deactivates scaling constraints"""
        if self.config.add_reaktoro_chemistry:
            for scalant in self.config.selected_scalants.keys():
                self.ro_unit.eq_max_scaling_tendency[scalant].deactivate()
                self.ro_unit.maximum_scaling_tendency[scalant].fix()

    def build_retained_composition(self):
        """builds Reaktoro input composition for water_removal mode: feed solute flows
        minus solute flows removed through the membrane (mixed permeate), at feed
        water flow. Reaktoro speciates this at feed pH (speciation block absorbs any
        charge imbalance at solver iterates), the water removal modifier then
        concentrates it to the target state"""
        if self.ro_unit.find_component("reaktoro_feed_flow_mol_phase_comp") is not None:
            return self.ro_unit.reaktoro_feed_flow_mol_phase_comp
        feed_state = self.ro_unit.feed_side.properties[0, self.first_node]
        permeate = self.ro_unit.mixed_permeate[0]
        comps = ["H2O"] + list(self.solutes)
        self.ro_unit.reaktoro_feed_flow_mol_phase_comp = Var(
            ["Liq"],
            comps,
            initialize=lambda b, p, j: value(feed_state.flow_mol_phase_comp[p, j]),
            bounds=(0, None),
            units=pyunits.mol / pyunits.s,
            doc="Reaktoro input composition, feed minus solutes permeated",
        )
        flows = self.ro_unit.reaktoro_feed_flow_mol_phase_comp

        @self.ro_unit.Constraint(["Liq"], comps)
        def eq_reaktoro_feed_flow_mol_phase_comp(b, p, j):
            if j == "H2O":
                return flows[p, j] == feed_state.flow_mol_phase_comp[p, j]
            return (
                flows[p, j]
                == feed_state.flow_mol_phase_comp[p, j]
                - permeate.flow_mol_phase_comp[p, j]
            )

        return flows

    def build_water_removal_modifiers(self, name, target_state):
        """builds chemistry modifier that takes the retained composition (feed minus
        permeated solutes, at feed water, see build_retained_composition) to target
        state (e.g. interface at final node) by removing water so that TDS (mass) to
        water ratio matches target state (TDS based approach with per-ion transport).
        Water removal is charge neutral, so no charge correction is needed.
        returns chemistry modifier dict"""
        flows = self.build_retained_composition()
        mw = self.config.default_property_package.mw_comp
        water_var = Var(
            initialize=0,
            bounds=(0, None),
            units=pyunits.mol / pyunits.s,
            doc=f"Water removed from feed to reach {name} TDS",
        )
        self.ro_unit.add_component(f"{name}_water_removed", water_var)
        self.ro_unit.add_component(
            f"eq_{name}_water_removed",
            Constraint(
                expr=(flows["Liq", "H2O"] - water_var)
                * sum(
                    target_state.flow_mol_phase_comp["Liq", j] * mw[j]
                    for j in self.solutes
                )
                == target_state.flow_mol_phase_comp["Liq", "H2O"]
                * sum(flows["Liq", j] * mw[j] for j in self.solutes)
            ),
        )
        return {"H2O_evaporation": water_var}

    def get_reaktoro_feed_options(self, composition=None):
        """reaktoro options with feed speciation (feed pH and pE), composition defaults
        to feed composition"""
        feed_state = self.ro_unit.feed_side.properties[0, self.first_node]
        if composition is None:
            composition = feed_state.flow_mol_phase_comp
        options = ReaktoroOptionsContainer()
        options.system_state_option("temperature", feed_state.temperature)
        # use RO inlet pressure (not unit feed port, which is pump inlet with
        # integrated pump) so speciation is independent of pump configuration
        options.system_state_option("pressure", feed_state.pressure)
        options.system_state_option("pH", self.feed_pH)
        if self.config.track_pE:
            options.system_state_option("pE", self.feed_pE)
        options.aqueous_phase_option("composition", composition)
        return options

    def get_reaktoro_constant_pH_options(self, state):
        """reaktoro options using apparent composition of state at feed pH and pE"""
        options = ReaktoroOptionsContainer()
        options.system_state_option("temperature", state.temperature)
        options.system_state_option("pressure", state.pressure)
        options.system_state_option("pH", self.feed_pH)
        if self.config.track_pE:
            options.system_state_option("pE", self.feed_pE)
        options.aqueous_phase_option("composition", state.flow_mol_phase_comp)
        options["build_speciation_block"] = False
        options["assert_charge_neutrality"] = False
        return options

    def add_reaktoro_chemistry(self):
        """adds reaktoro block for scaling at interface in final node, and optional
        block for bulk pH in final node"""
        mode = self.config.interface_speciation
        if mode not in ("constant_pH", "water_removal"):
            raise ConfigurationError(
                f"{self.name} interface_speciation must be 'constant_pH' or "
                f"'water_removal', got {mode}"
            )
        if mode == "constant_pH" and self.config.use_bulkcomp_for_effluent_pH:
            raise ConfigurationError(
                f"{self.name} use_bulkcomp_for_effluent_pH requires "
                "interface_speciation='water_removal', constant_pH mode assumes "
                "no pH change across the feed channel"
            )
        outputs = {}
        for scalant in self.ro_unit.scaling_tendency:
            outputs[("scalingTendency", scalant)] = self.ro_unit.scaling_tendency[
                scalant
            ]
        if self.config.add_alkalinity:
            self.ro_unit.interface_alkalinity = Var(
                initialize=1,
                units=pyunits.mg / pyunits.L,
                doc="Alkalinity (mg/L as CaCO3)",
            )
            outputs[("alkalinityAsCaCO3", None)] = self.ro_unit.interface_alkalinity
        ro_cp_interface = self.ro_unit.feed_side.properties_interface[0, self.last_node]
        iscale.set_scaling_factor(ro_cp_interface.pressure, 1e-5)  # ensure its scaled!
        if mode == "constant_pH":
            self.eq_interface_pH = Constraint(expr=self.ro_interface_pH == self.feed_pH)
            if self.config.track_pE:
                self.eq_interface_pE = Constraint(
                    expr=self.ro_interface_pE == self.feed_pE
                )
            self.reaktoro_options = self.get_reaktoro_constant_pH_options(
                ro_cp_interface
            )
        else:
            outputs[("pH", None)] = self.ro_interface_pH
            if self.config.track_pE:
                outputs[("pE", None)] = self.ro_interface_pE
            modifiers = self.build_water_removal_modifiers("interface", ro_cp_interface)
            self.reaktoro_options = self.get_reaktoro_feed_options(
                self.ro_unit.reaktoro_feed_flow_mol_phase_comp
            )
            self.reaktoro_options["chemistry_modifier"] = modifiers
            self.reaktoro_options.system_state_modifier_option(
                "pressure", ro_cp_interface.pressure
            )
        self.reaktoro_options["outputs"] = outputs
        self.reaktoro_options.update_with_user_options(self.config.reaktoro_options)
        self.scaling_block = ReaktoroBlock(**self.reaktoro_options)
        if (
            self.config.use_bulkcomp_for_effluent_pH == False
            and self.config.use_interfacecomp_for_effluent_pH
        ):
            self.eq_bulk_interface_ph = Constraint(
                expr=self.retentate_pH == self.ro_interface_pH
            )
            if self.config.track_pE:
                self.eq_bulk_interface_pE = Constraint(
                    expr=self.retentate_pE == self.ro_interface_pE
                )
        elif self.config.use_bulkcomp_for_effluent_pH:
            outputs = {("pH", None): self.retentate_pH}
            if self.config.track_pE:
                outputs[("pE", None)] = self.retentate_pE
            if self.config.add_alkalinity:
                self.ro_unit.alkalinity = Var(
                    initialize=1,
                    units=pyunits.mg / pyunits.L,
                    doc="Alkalinity (mg/L as CaCO3)",
                )
                outputs[("alkalinityAsCaCO3", None)] = self.ro_unit.alkalinity
            ro_bulk = self.ro_unit.feed_side.properties[0, self.last_node]
            modifiers = self.build_water_removal_modifiers("bulk", ro_bulk)
            bulk_options = self.get_reaktoro_feed_options(
                self.ro_unit.reaktoro_feed_flow_mol_phase_comp
            )
            bulk_options["chemistry_modifier"] = modifiers
            bulk_options.system_state_modifier_option("pressure", ro_bulk.pressure)
            iscale.set_scaling_factor(ro_bulk.pressure, 1e-5)  # ensure its scaled!
            bulk_options["outputs"] = outputs
            bulk_options.update_with_user_options(self.config.reaktoro_options)
            self.bulk_ph_block = ReaktoroBlock(**bulk_options)

    # ------------------------------------------------------------------
    # operation
    def set_fixed_operation(self):
        """fixes operation point for RO unit model"""
        if self.config.add_feed_pump:
            self.pump.set_fixed_operation()

        if self.config.add_erd:
            self.ERD.set_fixed_operation()
        # Default membrane performance metrics
        self.ro_unit.A_comp[0, "H2O"].fix(
            value(
                pyunits.convert(
                    DEFAULT_A_COMP, to_units=pyunits.m / pyunits.s / pyunits.Pa
                )
            )
        )
        for j, B in self.B_comp_values.items():
            self.ro_unit.B_comp[0, j].fix(B)

        # Default module design metrics
        self.ro_unit.area.fix(100)
        self.ro_unit.length.unfix()
        self.ro_unit.width.unfix()
        # guess for initial operation, this gets length and width
        self.ro_unit.feed_side.velocity[0, 0].fix(0.1)

        # module design
        self.ro_unit.feed_side.channel_height.fix(1 / 10 / 100)
        self.ro_unit.feed_side.spacer_porosity.fix(0.85)
        self.ro_unit.permeate.pressure[0].fix(101325)

        self.ro_unit.recovery_vol_phase[0.0, "Liq"].setlb(0.03)
        self.ro_unit.recovery_vol_phase[0.0, "Liq"].setub(0.98)
        for d in list(self.ro_unit.length_domain):
            self.ro_unit.feed_side.velocity[0, d].setub(0.25)
            self.ro_unit.feed_side.velocity[0, d].setlb(0.01)

        # Deal with low flows
        self.ro_unit.feed_side.cp_modulus.setub(50)
        self.ro_unit.feed_side.cp_modulus.setlb(0.0)
        # Deals with low feed salinity
        self.ro_unit.feed_side.K.setlb(1e-6)
        self.ro_unit.feed_side.friction_factor_darcy.setub(200)
        self.ro_unit.recovery_objective = Objective(
            expr=(
                self.config.target_inlet_velocity
                - self.ro_unit.feed_side.velocity[0, 0]
            )
            ** 2
            + (
                self.config.target_recovery
                - self.ro_unit.recovery_vol_phase[0.0, "Liq"]
            )
            ** 2
            + (
                self.config.target_water_flux
                - 3600 * self.ro_unit.flux_mass_phase_comp_avg[0.0, "Liq", "H2O"]
            )
            ** 2  # roughly LMH),
        )
        self.ro_unit.recovery_objective.deactivate()

    def set_optimization_operation(self):
        """unfixes operation for optimization"""
        if self.config.add_feed_pump:
            self.pump.set_optimization_operation()

        if self.config.add_erd:
            self.ERD.set_optimization_operation()
        self.ro_unit.area.unfix()
        self.ro_unit.width.unfix()
        self.ro_unit.length.unfix()
        self.ro_unit.width.setub(1e6)
        self.ro_unit.length.setub(1e3)
        self.ro_unit.area.setlb(1)
        self.ro_unit.width.setlb(0.1)
        self.ro_unit.length.setlb(0.1)
        self.ro_unit.feed_side.velocity[0, 0].unfix()
        self.ro_unit.recovery_vol_phase[0.0, "Liq"].unfix()
        self.ro_unit.recovery_vol_phase[0.0, "Liq"].setlb(0.25)
        self.ro_unit.recovery_vol_phase[0.0, "Liq"].setub(0.95)
        self.eq_minimum_tds_rejection.activate()
        self.activate_scaling_constraints()
        # set min flux to be greater then 0.5 LMH
        for idx, flux in self.ro_unit.flux_mass_phase_comp.items():
            if "H2O" in idx:
                flux.setlb(0.5 * pyunits.kg / (pyunits.m**2 * pyunits.hr))
                flux.setub(100 * pyunits.kg / (pyunits.m**2 * pyunits.hr))

    # ------------------------------------------------------------------
    # scaling
    def scale_before_initialization(self, **kwargs):
        """scales the unit before initialization"""
        for var in [
            self.feed_pH,
            self.retentate_pH,
            self.product_pH,
            self.ro_interface_pH,
        ]:
            iscale.set_scaling_factor(var, 1)
        if self.config.track_pE:
            for var in [
                self.feed_pE,
                self.retentate_pE,
                self.product_pE,
                self.ro_interface_pE,
            ]:
                iscale.set_scaling_factor(var, 1)
        if self.ro_unit.find_component("monotone_cp_constraint") is not None:
            for eq in self.ro_unit.monotone_cp_constraint.values():
                iscale.constraint_scaling_transform(eq, 1)
        iscale.constraint_scaling_transform(self.eq_minimum_tds_rejection, 1)

        prop_scaling = self.get_default_scaling_factors()
        if self.config.add_feed_pump:
            self.pump.scale_before_initialization()

        if self.config.add_erd:
            self.ERD.scale_before_initialization()

        # water removal for water_removal speciation mode, constraint is product of
        # water flow and TDS mass flow
        mw = self.config.default_property_package.mw_comp
        sf_tds_mass = 1 / sum(value(mw[j]) / prop_scaling[j] for j in self.solutes)
        flows = self.ro_unit.find_component("reaktoro_feed_flow_mol_phase_comp")
        if flows is not None:
            for (p, j), v in flows.items():
                sf = prop_scaling["H2O_mol" if j == "H2O" else j]
                iscale.set_scaling_factor(v, sf)
                iscale.constraint_scaling_transform(
                    self.ro_unit.eq_reaktoro_feed_flow_mol_phase_comp[p, j], sf
                )
        for name in ["interface", "bulk"]:
            water_var = self.ro_unit.find_component(f"{name}_water_removed")
            if water_var is None:
                continue
            iscale.set_scaling_factor(water_var, prop_scaling["H2O_mol"])
            iscale.constraint_scaling_transform(
                self.ro_unit.find_component(f"eq_{name}_water_removed"),
                prop_scaling["H2O_mol"] * sf_tds_mass,
            )

        # scale ph constraints
        for name in [
            "eq_interface_pH",
            "eq_interface_pE",
            "eq_retentate_pH",
            "eq_retentate_pE",
            "eq_product_pH",
            "eq_product_pE",
            "eq_bulk_interface_ph",
            "eq_bulk_interface_pE",
        ]:
            eq = self.find_component(name)
            if eq is not None:
                iscale.constraint_scaling_transform(eq, 1)

        # scale scaling constraints if they exist
        if self.config.add_reaktoro_chemistry:
            for scalant, max_tendency in self.config.selected_scalants.items():
                sf = 1 / (max_tendency)
                iscale.set_scaling_factor(self.ro_unit.scaling_tendency[scalant], sf)
                iscale.set_scaling_factor(
                    self.ro_unit.maximum_scaling_tendency[scalant], sf
                )
                iscale.constraint_scaling_transform(
                    self.ro_unit.eq_max_scaling_tendency[scalant],
                    sf,
                )
            if self.config.add_alkalinity:
                iscale.set_scaling_factor(self.ro_unit.interface_alkalinity, 1)
            if self.config.add_alkalinity and self.config.use_bulkcomp_for_effluent_pH:
                iscale.set_scaling_factor(self.ro_unit.alkalinity, 1)
        # scale RO unit
        h2o_rate = 1 / prop_scaling["H2O"]
        area_scale = 1 / (
            h2o_rate * 3600 * 0.5 / 25
        )  # kg/s 25 LMH assume ~10 % recovery
        iscale.set_scaling_factor(self.ro_unit.area, area_scale)
        iscale.constraint_scaling_transform(self.ro_unit.eq_area, area_scale)
        iscale.set_scaling_factor(self.ro_unit.width, area_scale / 10)
        iscale.set_scaling_factor(self.ro_unit.length, 1)
        if self.config.default_costing_package is not None:
            iscale.set_scaling_factor(
                self.config.default_costing_package.reverse_osmosis.factor_membrane_replacement,
                1,
            )
            iscale.set_scaling_factor(
                self.config.default_costing_package.reverse_osmosis.membrane_cost,
                1 / 10,
            )
            iscale.set_scaling_factor(
                self.config.default_costing_package.reverse_osmosis.high_pressure_membrane_cost,
                1 / 10,
            )
            scu.calculate_scale_from_dependent_vars(
                self.ro_unit.costing.capital_cost,
                self.ro_unit.costing.capital_cost_constraint,
                [self.ro_unit.area],
            )
            scu.calculate_scale_from_dependent_vars(
                self.ro_unit.costing.fixed_operating_cost,
                self.ro_unit.costing.fixed_operating_cost_constraint,
                [self.ro_unit.area],
            )

    def get_default_scaling_factors(self):
        """returns flow scaling factors from default property package,
        H2O is on mass basis, H2O_mol and ions on mol basis"""
        pp = self.config.default_property_package
        scale_factors = {}
        scale_factors["H2O_mol"] = pp._default_scaling_factors[
            "flow_mol_phase_comp", ("Liq", "H2O")
        ]
        scale_factors["H2O"] = scale_factors["H2O_mol"] / value(pp.mw_comp["H2O"])
        for ion in self.solutes:
            scale_factors[ion] = pp._default_scaling_factors[
                "flow_mol_phase_comp", ("Liq", ion)
            ]
        return scale_factors

    # ------------------------------------------------------------------
    # initialization
    def init_ro_unit(self, ro_unit):
        ro_unit.area.unfix()
        ro_unit.feed_side.velocity[0, 0].unfix()
        ro_unit.recovery_objective.activate()
        ro_unit.initialize(initialization_degrees_of_freedom=2)
        ro_unit.area.fix()
        ro_unit.feed_side.velocity[0, 0].fix()
        ro_unit.recovery_objective.deactivate()

    def initialize_unit(self):
        if self.config.add_feed_pump:
            self.pump.initialize()
            propagate_state(self.pump_to_ro)
        self.init_ro_unit(self.ro_unit)
        if self.config.add_erd:
            propagate_state(self.ro_to_erd)
            self.ERD.initialize()
        if self.config.add_reaktoro_chemistry:
            flows = self.ro_unit.find_component("reaktoro_feed_flow_mol_phase_comp")
            if flows is not None:
                for idx, v in flows.items():
                    calculate_variable_from_constraint(
                        v, self.ro_unit.eq_reaktoro_feed_flow_mol_phase_comp[idx]
                    )
            for name in ["interface", "bulk"]:
                water_eq = self.ro_unit.find_component(f"eq_{name}_water_removed")
                if water_eq is not None:
                    calculate_variable_from_constraint(
                        self.ro_unit.find_component(f"{name}_water_removed"), water_eq
                    )
            if self.find_component("eq_interface_pH") is not None:
                calculate_variable_from_constraint(
                    self.ro_interface_pH, self.eq_interface_pH
                )
            if self.find_component("eq_interface_pE") is not None:
                calculate_variable_from_constraint(
                    self.ro_interface_pE, self.eq_interface_pE
                )
            self.scaling_block.initialize()
            self.scaling_block.display_jacobian_scaling()
            if self.config.use_bulkcomp_for_effluent_pH:
                self.bulk_ph_block.initialize()
                self.bulk_ph_block.display_jacobian_scaling()
            else:
                self.retentate_pH.value = self.ro_interface_pH.value
                if self.config.track_pE:
                    self.retentate_pE.value = self.ro_interface_pE.value
        if self.find_component("eq_retentate_pH") is not None:
            calculate_variable_from_constraint(self.retentate_pH, self.eq_retentate_pH)
        calculate_variable_from_constraint(self.product_pH, self.eq_product_pH)
        if self.config.track_pE:
            if self.find_component("eq_retentate_pE") is not None:
                calculate_variable_from_constraint(
                    self.retentate_pE, self.eq_retentate_pE
                )
            calculate_variable_from_constraint(self.product_pE, self.eq_product_pE)

    # ------------------------------------------------------------------
    # reporting
    def get_model_state_dict(self):
        """Returns a dictionary with the model state"""
        unit_dofs = degrees_of_freedom(self)
        ro = self.ro_unit
        ro_domains = list(ro.length_domain)
        lmh = pyunits.L / (pyunits.m**2 * pyunits.hr)
        feed = ro.feed_side.properties[0, self.first_node]
        retentate = ro.feed_side.properties[0, self.last_node]
        permeate = ro.mixed_permeate[0]

        def _stream(state, pH, pressure, tds):
            stream = {
                "pH": pH,
                "Pressure": pyunits.convert(pressure, to_units=pyunits.bar),
                "Temperature": state.temperature,
                "Flow rate": state.flow_vol_phase["Liq"],
                "TDS": tds,
            }
            for j in self.solutes:
                stream[j] = state.conc_mass_phase_comp["Liq", j]
            return stream

        model_state_dict = {
            "Model": {"DOFs": unit_dofs},
            "RO design": {
                "Area": ro.area,
                "Length": ro.length,
                "Width": ro.width,
            },
            "RO operation": {
                "Average flux": pyunits.convert(
                    ro.flux_mass_phase_comp_avg[0, "Liq", "H2O"],
                    to_units=pyunits.kg / (pyunits.m**2 * pyunits.hr),
                ),
                "Inlet flux": pyunits.convert(
                    ro.flux_mass_phase_comp[0, ro_domains[1], "Liq", "H2O"],
                    to_units=pyunits.kg / (pyunits.m**2 * pyunits.hr),
                ),
                "Outlet flux": pyunits.convert(
                    ro.flux_mass_phase_comp[0, ro_domains[-1], "Liq", "H2O"],
                    to_units=pyunits.kg / (pyunits.m**2 * pyunits.hr),
                ),
                "Inlet velocity": ro.feed_side.velocity[0, 0],
                "Outlet velocity": ro.feed_side.velocity[0, 1],
                "Recovery": ro.recovery_vol_phase[0.0, "Liq"],
                "TDS rejection": self.tds_rejection,
            },
            "Inlet": _stream(feed, self.feed_pH, ro.inlet.pressure[0], self.feed_tds),
            "Retentate": _stream(
                retentate,
                self.retentate_pH,
                ro.retentate.pressure[0],
                self.retentate_tds,
            ),
            "Permeate": _stream(
                permeate, self.product_pH, ro.permeate.pressure[0], self.product_tds
            ),
            "Ion rejection": {
                j: ro.rejection_phase_comp[0, "Liq", j] for j in self.solutes
            },
            "Ion permeability (B)": {
                j: pyunits.convert(ro.B_comp[0, j], to_units=lmh)
                for j in self.solutes
                if j not in ro._balance_ions
            },
            "Charge balance B": {},
        }
        first_x = ro.difference_elements.first()
        last_x = ro.difference_elements.last()
        for j in ro._balance_ions:
            model_state_dict["Charge balance B"][f"{j} inlet"] = pyunits.convert(
                ro.B_balance[0, first_x, j], to_units=lmh
            )
            model_state_dict["Charge balance B"][f"{j} outlet"] = pyunits.convert(
                ro.B_balance[0, last_x, j], to_units=lmh
            )
        if ro._balance_pair is not None:
            model_state_dict["Charge balance B"]["Ratio"] = ro.charge_balance_ratio
        if self.config.track_pE:
            model_state_dict["Inlet"]["pE"] = self.feed_pE
            model_state_dict["Retentate"]["pE"] = self.retentate_pE
            model_state_dict["Permeate"]["pE"] = self.product_pE
        if self.config.add_reaktoro_chemistry:
            model_state_dict["Scaling potential"] = {}
            model_state_dict["Maximum scaling potential"] = {}
            for scalant in ro.scaling_tendency:
                model_state_dict["Scaling potential"][scalant] = ro.scaling_tendency[
                    scalant
                ]
                model_state_dict["Maximum scaling potential"][scalant] = (
                    ro.maximum_scaling_tendency[scalant]
                )
            model_state_dict["Interface"] = {"pH": self.ro_interface_pH}
            if self.config.track_pE:
                model_state_dict["Interface"]["pE"] = self.ro_interface_pE
            model_state_dict["Interface"]["TDS"] = self.interface_tds[last_x]
            if ro.find_component("interface_alkalinity") is not None:
                model_state_dict["Interface"][
                    "Alkalinity (mg/L as CaCO3)"
                ] = ro.interface_alkalinity
            if ro.find_component("alkalinity") is not None:
                model_state_dict["Retentate"][
                    "Alkalinity (mg/L as CaCO3)"
                ] = ro.alkalinity
        if self.config.default_costing_package is not None:
            model_state_dict["Captial cost"] = ro.costing.capital_cost
            model_state_dict["Fixed operating cost"] = ro.costing.fixed_operating_cost
        if self.config.add_feed_pump:
            self.pump.report()
        if self.config.add_erd:
            self.ERD.report()
        return model_state_dict
