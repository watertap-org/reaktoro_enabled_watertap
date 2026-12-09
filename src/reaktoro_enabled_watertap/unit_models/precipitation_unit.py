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

from reaktoro_enabled_watertap.utils.watertap_flowsheet_block import (
    WaterTapFlowsheetBlockData,
)
from reaktoro_enabled_watertap.utils.reaktoro_utils import (
    ViablePrecipitants,
    ViableReagents,
    ReaktoroOptionsContainer,
)
from idaes.core.util.model_statistics import degrees_of_freedom

from pyomo.environ import (
    Var,
    Constraint,
    value,
    Expression,
    Reals,
    units as pyunits,
)
from pyomo.common.config import ConfigValue
from idaes.core import (
    declare_process_block_class,
)
from idaes.core import UnitModelCostingBlock
import idaes.core.util.scaling as iscale
from watertap.unit_models.stoichiometric_reactor import (
    StoichiometricReactor,
)
from reaktoro_enabled_watertap.utils import scale_utils as scu

from reaktoro_pse.reaktoro_block import ReaktoroBlock
from collections import OrderedDict

__author__ = "Alexander V. Dudchenko"


@declare_process_block_class("PrecipitationUnit")
class PrecipitationUnitData(WaterTapFlowsheetBlockData):
    CONFIG = WaterTapFlowsheetBlockData.CONFIG()
    CONFIG.declare(
        "selected_reagents",
        ConfigValue(
            default=["CaO", "Na2CO3"],
            description="List of reagents to add to reactor",
            doc="""
            This selects reagents from ViableReagents class and adds them to reactor. 
            Default available reagents are CaO, and Na2CO3. 
            To add additional reagents, pass initialized ViableReagent
            object with registered new reagents into viable_reagents config option.
            """,
        ),
    )

    CONFIG.declare(
        "viable_reagents",
        ConfigValue(
            default=None,
            description="ViableReagents class that defines all possible reagents",
            doc="""
                Should be a ViableReagents class that contains all of the selected reagents
            """,
        ),
    )
    CONFIG.declare(
        "selected_precipitants",
        ConfigValue(
            default=["Calcite"],
            description="List of precipitants that should form in the reactor",
            doc="""
            This selects precipitants to form in reactor from Viableprecipitants class and adds them to reactor. 
            Default available precipitants are Calcite, Gypsum, and Brucite.
            To add additional precipitants, pass initialized Viableprecipitants
            object with registered new precipitants into selected_precipitants config option.
            """,
        ),
    )
    CONFIG.declare(
        "viable_precipitants",
        ConfigValue(
            default=None,
            description="Viableprecipitants class that defines all possible precipitants that can form",
            doc="""
                Should be a Viableprecipitants class that defines information for all formed precipitants
            """,
        ),
    )
    CONFIG.declare(
        "add_reaktoro_chemistry",
        ConfigValue(
            default=True,
            description="To use Reaktoro-PSE for estimating amount of solids formed",
            doc="""
            If True, builds a reaktoro block and uses it to calculate how much solids form based on feed
            composition adn amount of added reagent. 
            """,
        ),
    )
    CONFIG.declare(
        "add_non_eq_reaktoro_chemistry",
        ConfigValue(
            default=False,
            description="To use Reaktoro-PSE for estimating amount of solids formed",
            doc="""
            If True, builds a reaktoro block and uses it to calculate how much solids form based on feed
            composition adn amount of added reagent. 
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
        "add_alkalinity",
        ConfigValue(
            default=True,
            description="Defines if to add alkalinity to Reaktoro output",
            doc="""
                Defines if to add alkalinity to Reaktoro output, this will use Reaktoro to calculate alkalinity
            """,
        ),
    )
    CONFIG.declare(
        "add_hardness",
        ConfigValue(
            default=False,
            description="Defines if to add Calcium and Magnesium hardness precipitate output",
            doc="""
            This will calculate Calcium (if present), Magnesium (if present) and Total hardness as CaCO3.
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
        "equilibrate_with_atmosphere",
        ConfigValue(
            default=False,
            domain=bool,
            description="Unit is open to atmosphere",
            doc="""
            If True, pressure equality between inlet and outlet is removed, and outlet (and waste) pressure
            is fixed to atmospheric_pressure (e.g. softening in an open basin). Reaktoro chemistry is evaluated
            at the outlet (atmospheric) pressure.
            """,
        ),
    )
    CONFIG.declare(
        "atmospheric_pressure",
        ConfigValue(
            default=1 * pyunits.atm,
            description="Atmospheric pressure",
            doc="""
            Pressure (with pyomo units) outlet is fixed to when equilibrate_with_atmosphere is True
            """,
        ),
    )
    CONFIG.declare(
        "dissolve_oxygen_in_softening",
        ConfigValue(
            default=False,
            domain=bool,
            description="Equilibrate water with O2 in air",
            doc="""
            If True, the reaktoro block is opened to O2 gas at fixed O2 fugacity (system_state_modifier O2_fugacity),
            O2 is taken up (or stripped) until equilibrium is reached (e.g. aeration in softening, which oxidizes
            Mn and Fe). Requires a Reaktoro database that contains O2 (e.g. wateq4f.dat or phreeqc.dat),
            and track_pE should be enabled to track redox state.
            """,
        ),
    )
    CONFIG.declare(
        "O2_fugacity",
        ConfigValue(
            default=0.21,
            description="Fugacity of O2 in air (bar)",
            doc="""
            O2 fugacity (bar) used when dissolve_oxygen_in_softening is True. 0.21 is a good default for
            open basin at sea level and moderate temperature.
            """,
        ),
    )

    CONFIG.declare(
        "oxygen_dose",
        ConfigValue(
            default=None,
            description="Fixed dose of O2 added in softening",
            doc="""
            Dose of O2 (pyomo units, or float in mg/L) added to the water (e.g. aeration or pure O2 injection).
            O2 is added to Reaktoro as a chemistry modifier, so final dissolved O2 is the result of equilibrium
            (feed DO + dose - O2 consumed by oxidation of Mn, Fe etc.). Requires a Reaktoro database with O2
            (e.g. wateq4f.dat) and track_pE should be enabled.
            """,
        ),
    )
    CONFIG.declare(
        "dissolved_oxygen_target",
        ConfigValue(
            default=None,
            description="Target dissolved O2 concentration at outlet",
            doc="""
            Dissolved O2 (pyomo units, or float in mg/L) at outlet after equilibrium. O2 is added to Reaktoro
            as a chemistry modifier (oxygen_dose), and dose is solved for so dissolved O2 at equilibrium matches
            the target. Note the dose can only add O2, so a target below what is reached without dosing
            (feed DO - O2 consumed by oxidation) is infeasible.
            """,
        ),
    )

    def build(self):
        super().build()
        if self.config.viable_reagents is None:
            self.config.viable_reagents = ViableReagents()
        if self.config.viable_precipitants is None:
            self.config.viable_precipitants = ViablePrecipitants()
        self.selected_precipitants = {
            key: self.config.viable_precipitants[key]
            for key in self.config.selected_precipitants
        }

        self.selected_reagents = {
            key: self.config.viable_reagents[key]
            for key in self.config.selected_reagents
        }

        self.precipitation_reactor = StoichiometricReactor(
            property_package=self.config.default_property_package,
            reagent=self.selected_reagents,
            precipitate=self.selected_precipitants,
        )
        self.precipitation_reactor.precipitation_reactor.properties_out[
            0
        ].conc_mass_phase_comp[...]
        self.precipitation_reactor.precipitation_reactor.properties_out[
            0
        ].flow_mass_phase_comp[...]

        self.precipitation_reactor.dissolution_reactor.properties_in[
            0
        ].conc_mass_phase_comp[...]
        self.precipitation_reactor.dissolution_reactor.properties_in[
            0
        ].flow_mass_phase_comp[...]
        self.precipitation_reactor.dissolution_reactor.properties_out[
            0
        ].flow_mass_phase_comp[...]
        self.precipitation_reactor.dissolution_reactor.properties_out[
            0
        ].conc_mass_phase_comp[...]
        self.precipitation_reactor.separator.waste_state[0].conc_mass_phase_comp[...]
        self.precipitation_reactor.separator.waste_state[0].flow_mass_phase_comp[...]

        self.precipitation_reactor.pH = Var(
            ["inlet", "outlet"],
            initialize=7,
            units=pyunits.dimensionless,
            bounds=(0, 13),
        )
        if self.config.track_pE:
            self.precipitation_reactor.pE = Var(
                ["inlet", "outlet"],
                initialize=0,
                units=pyunits.dimensionless,
                bounds=(None, None),
            )
        if self.config.default_costing_package is not None:
            self.precipitation_reactor.costing = UnitModelCostingBlock(
                flowsheet_costing_block=self.config.default_costing_package,
                **self.config.default_costing_package_kwargs,
            )

            self.precipitation_reactor.reagent_cost = Var(
                list(self.selected_reagents.keys()),
                units=self.config.default_costing_package.base_currency / pyunits.kg,
                # mutable=True,
                domain=Reals,
            )

            for reagent, reagent_config in self.selected_reagents.items():
                self.precipitation_reactor.reagent_cost[reagent].fix(
                    reagent_config["cost"]
                )

                self.config.default_costing_package.register_flow_type(
                    f"{self.name}_reagent_{reagent}".replace(".", "_"),
                    self.precipitation_reactor.reagent_cost[reagent],
                )
                # we adjust the mass by purity, as the flow_mass_reagent
                self.config.default_costing_package.cost_flow(
                    self.precipitation_reactor.flow_mass_reagent[reagent],
                    f"{self.name}_reagent_{reagent}".replace(".", "_"),
                )
        self.add_sludge_mass_estimation()
        if self.config.equilibrate_with_atmosphere:
            # break pressure equality between inlet and outlet, outlet pressure
            # is fixed to atmospheric in set_fixed_operation, and propagates
            # to treated and waste streams
            self._get_first_control_volume().pressure_balance.deactivate()
        if self.config.dissolve_oxygen_in_softening:
            if not (
                self.config.add_reaktoro_chemistry
                or self.config.add_non_eq_reaktoro_chemistry
            ):
                raise ValueError(
                    "dissolve_oxygen_in_softening requires add_reaktoro_chemistry or add_non_eq_reaktoro_chemistry"
                )
            self.precipitation_reactor.O2_fugacity = Var(
                initialize=self.config.O2_fugacity,
                units=pyunits.dimensionless,
                doc="O2 fugacity (bar) water is equilibrated with",
            )
            self.precipitation_reactor.O2_fugacity.fix()
        if self._has_oxygen_dosing():
            self._build_oxygen_dosing()
        if self.config.add_reaktoro_chemistry:
            self.add_reaktoro_chemistry()
        elif self.config.add_non_eq_reaktoro_chemistry:
            self.add_non_eq_reaktoro_chemistry()
        else:
            self.build_equality_ph_pe_constraints()
        if self.config.add_hardness:
            self.add_hardness()
        inlet_vars = {"pH": self.precipitation_reactor.pH["inlet"]}
        outlet_vars = {"pH": self.precipitation_reactor.pH["outlet"]}
        if self.config.track_pE:
            inlet_vars["pE"] = self.precipitation_reactor.pE["inlet"]
            outlet_vars["pE"] = self.precipitation_reactor.pE["outlet"]
        self.register_port(
            "inlet",
            self.precipitation_reactor.inlet,
            inlet_vars,
        )
        self.register_port(
            "outlet",
            self.precipitation_reactor.outlet,
            outlet_vars,
        )
        self.register_port(
            "sludge",
            self.precipitation_reactor.waste,
            outlet_vars,
        )

    def _get_first_control_volume(self):
        """returns first control volume in reactor (dissolution reactor if reagents are added)"""
        if self.precipitation_reactor.has_dissolution_reaction:
            return self.precipitation_reactor.dissolution_reactor
        return self.precipitation_reactor.precipitation_reactor

    def _get_reaktoro_pressure(self):
        """pressure at which reaktoro chemistry is evaluated, when open to atmosphere
        we use outlet (atmospheric) pressure"""
        cv = self._get_first_control_volume()
        if self.config.equilibrate_with_atmosphere:
            return cv.properties_out[0].pressure
        return cv.properties_in[0].pressure

    _O2_mw = 31.998 * pyunits.g / pyunits.mol
    _O2_modifier = "O2_dose"

    def _has_oxygen_dosing(self):
        return (
            self.config.oxygen_dose is not None
            or self.config.dissolved_oxygen_target is not None
        )

    def _has_oxygen_target(self):
        return self.config.dissolved_oxygen_target is not None

    @staticmethod
    def _to_mg_per_L(val):
        if isinstance(val, (int, float)):
            return float(val)
        return value(pyunits.convert(val, to_units=pyunits.mg / pyunits.L))

    def _build_oxygen_dosing(self):
        """builds O2 dose (added to reaktoro as chemistry modifier), and if
        dissolved_oxygen_target is provided, a constraint that sets dissolved O2
        at equilibrium to target concentration, so dose can be solved for"""
        oxygen_specs = [
            self.config.oxygen_dose is not None,
            self.config.dissolved_oxygen_target is not None,
            self.config.dissolve_oxygen_in_softening,
        ]
        if sum(oxygen_specs) > 1:
            raise ValueError(
                "Provide only one of oxygen_dose, dissolved_oxygen_target, or dissolve_oxygen_in_softening"
            )
        if not (
            self.config.add_reaktoro_chemistry
            or self.config.add_non_eq_reaktoro_chemistry
        ):
            raise ValueError(
                "oxygen_dose and dissolved_oxygen_target require add_reaktoro_chemistry or add_non_eq_reaktoro_chemistry"
            )
        flow_vol_in = (
            self._get_first_control_volume().properties_in[0].flow_vol_phase["Liq"]
        )
        # vars are placed on unit (not reactor) so reactor initialization
        # is not affected by target constraint
        self.oxygen_dose = Var(
            initialize=1,
            bounds=(0, None),
            units=pyunits.mg / pyunits.L,
            doc="Dose of O2 added",
        )
        self.flow_mol_O2_added = Var(
            initialize=1e-5,
            bounds=(0, None),
            units=pyunits.mol / pyunits.s,
            doc="Molar flow of O2 added",
        )
        self.eq_flow_mol_O2_added = Constraint(
            expr=self.flow_mol_O2_added
            == pyunits.convert(
                self.oxygen_dose * flow_vol_in / self._O2_mw,
                to_units=pyunits.mol / pyunits.s,
            )
        )
        if self._has_oxygen_target():
            self.dissolved_oxygen_target = Var(
                initialize=self._to_mg_per_L(self.config.dissolved_oxygen_target),
                units=pyunits.mg / pyunits.L,
                doc="Target dissolved O2 at outlet",
            )
            self.dissolved_oxygen_target.fix()
            self.flow_mol_dissolved_O2_out = Var(
                initialize=1e-5,
                units=pyunits.mol / pyunits.s,
                doc="Molar flow of dissolved O2 at outlet (from Reaktoro)",
            )
            self.dissolved_oxygen_out = Expression(
                expr=pyunits.convert(
                    self.flow_mol_dissolved_O2_out
                    * self._O2_mw
                    / self.precipitation_reactor.precipitation_reactor.properties_out[
                        0
                    ].flow_vol_phase["Liq"],
                    to_units=pyunits.mg / pyunits.L,
                ),
                doc="Dissolved O2 at outlet",
            )
            # dissolved O2 in treated water (outlet flow volume) matches target
            self.eq_dissolved_oxygen_target = Constraint(
                expr=self.dissolved_oxygen_out == self.dissolved_oxygen_target
            )

    def _add_oxygen_dose_to_reaktoro(self, chemistry_modifier, modifiers, outputs):
        """adds O2 dose as chemistry modifier (and dissolved O2 output when
        target is used), returns copy of modifier definitions with O2 dose"""
        if modifiers is None:
            modifiers = {}
        else:
            modifiers = dict(modifiers)
        if self._has_oxygen_dosing():
            modifiers[self._O2_modifier] = {"O": 2}
            chemistry_modifier[self._O2_modifier] = self.flow_mol_O2_added
            if self._has_oxygen_target() and outputs is not None:
                outputs[("speciesAmount", "O2")] = self.flow_mol_dissolved_O2_out
        if modifiers == {}:
            return None
        return modifiers

    def _estimate_oxygen_dose(self):
        """estimates O2 dose (mg/L) for initialization and scaling, for target
        we add O2 required to oxidize Mn and Fe (assumes Mn_2+ -> MnO2, Fe_2+ -> Fe(OH)3)
        """
        if self.config.oxygen_dose is not None:
            return self._to_mg_per_L(self.config.oxygen_dose)
        dose = self._to_mg_per_L(self.config.dissolved_oxygen_target)
        cv_in = self._get_first_control_volume().properties_in[0]
        flow_vol = value(cv_in.flow_vol_phase["Liq"])
        demand = {"Mn_2+": 0.5, "Fe_2+": 0.25}  # mol O2 per mol ion
        if flow_vol is not None and flow_vol > 0:
            for ion, mol_O2 in demand.items():
                if ("Liq", ion) in cv_in.flow_mol_phase_comp:
                    flow = value(cv_in.flow_mol_phase_comp["Liq", ion])
                    # mol/s * g/mol / (m3/s) = g/m3 = mg/L
                    dose += flow * mol_O2 * 31.998 / flow_vol
        return max(dose, 0.1)

    def _add_oxygen_modifier(self, reaktoro_options):
        """opens reaktoro block to O2 at fixed fugacity"""
        if self.config.dissolve_oxygen_in_softening:
            reaktoro_options.system_state_modifier_option(
                "O2_fugacity", self.precipitation_reactor.O2_fugacity
            )

    def build_equality_ph_pe_constraints(self):
        self.eq_outlet_pH = Constraint(
            expr=self.precipitation_reactor.pH["inlet"]
            == self.precipitation_reactor.pH["outlet"]
        )
        if self.config.track_pE:
            self.eq_outlet_pE = Constraint(
                expr=self.precipitation_reactor.pE["inlet"]
                == self.precipitation_reactor.pE["outlet"]
            )

    def add_sludge_mass_estimation(self):
        sludge_components = []
        for (
            phase,
            ion,
        ), obj in self.precipitation_reactor.separator.waste_state[
            0.0
        ].flow_mass_phase_comp.items():
            sludge_components.append(obj)
        for (
            precipitants,
            obj,
        ) in self.precipitation_reactor.flow_mass_precipitate.items():
            sludge_components.append(obj)

        self.precipitation_reactor.total_sludge_product = Expression(
            expr=sum(sludge_components)
        )

    def add_hardness(self):

        self.precipitation_reactor.hardness = Var(
            ["Ca", "Mg", "Total"],
            initialize=0,
            units=pyunits.mg / pyunits.L,
            doc="Hardness (mg/L as CaCO3)",
        )

        @self.precipitation_reactor.Constraint(["Ca", "Mg", "Total"])
        def eq_hardness(b, ion):
            if ion == "Ca":
                return b.hardness["Ca"] == pyunits.convert(
                    b.precipitation_reactor.properties_out[0].flow_mol_phase_comp[
                        "Liq", "Ca_2+"
                    ]
                    * (100.09 * pyunits.g / pyunits.mol)
                    / b.precipitation_reactor.properties_out[0].flow_vol_phase["Liq"],
                    to_units=pyunits.mg / pyunits.L,
                )
            elif ion == "Mg":
                return b.hardness["Mg"] == pyunits.convert(
                    b.precipitation_reactor.properties_out[0].flow_mol_phase_comp[
                        "Liq", "Mg_2+"
                    ]
                    * (100.09 * pyunits.g / pyunits.mol)
                    / b.precipitation_reactor.properties_out[0].flow_vol_phase["Liq"],
                    to_units=pyunits.mg / pyunits.L,
                )

            elif ion == "Total":
                return b.hardness["Total"] == b.hardness["Ca"] + b.hardness["Mg"]

    def add_reaktoro_chemistry(self):
        solvents = self.config.viable_reagents.create_solvent_constraint(
            self.precipitation_reactor, self.precipitation_reactor.flow_mol_reagent
        )
        reagents = {}
        for r in self.selected_reagents:
            reagents[r] = self.precipitation_reactor.flow_mol_reagent[r]

        if solvents is not None:

            for solvent in solvents:
                reagents[solvent] = self.precipitation_reactor.flow_mol_solvent[solvent]
        self.rkt_block_outputs = {("pH", None): self.precipitation_reactor.pH["outlet"]}
        if self.config.track_pE:
            self.rkt_block_outputs[("pE", None)] = self.precipitation_reactor.pE[
                "outlet"
            ]
        for (
            phase,
            obj,
        ) in self.precipitation_reactor.flow_mol_precipitate.items():
            self.rkt_block_outputs[("speciesAmount", phase)] = obj

        if self.config.add_alkalinity:
            self.precipitation_reactor.alkalinity = Var(
                initialize=1,
                units=pyunits.mg / pyunits.L,
                doc="Alkalinity (mg/L as CaCO3)",
            )
            self.rkt_block_outputs[("alkalinityAsCaCO3", None)] = (
                self.precipitation_reactor.alkalinity
            )

        self.reaktoro_options = ReaktoroOptionsContainer()
        self.reaktoro_options.system_state_option(
            "temperature",
            self.precipitation_reactor.dissolution_reactor.properties_in[0].temperature,
        )
        self.reaktoro_options.system_state_option(
            "pressure",
            self._get_reaktoro_pressure(),
        )
        self.reaktoro_options.system_state_option(
            "pH", self.precipitation_reactor.pH["inlet"]
        )
        if self.config.track_pE:
            self.reaktoro_options.system_state_option(
                "pE", self.precipitation_reactor.pE["inlet"]
            )
        self.reaktoro_options.aqueous_phase_option(
            "composition",
            self.precipitation_reactor.dissolution_reactor.properties_in[
                0
            ].flow_mol_phase_comp,
        )
        self.reaktoro_options["mineral_phase"] = {
            "phase_components": list(self.selected_precipitants.keys())
        }
        self.reaktoro_options["register_new_chemistry_modifiers"] = (
            self._add_oxygen_dose_to_reaktoro(
                reagents,
                self.config.viable_reagents.get_reaktoro_chemistry_modifiers(),
                self.rkt_block_outputs,
            )
        )
        self.reaktoro_options["chemistry_modifier"] = reagents
        self.reaktoro_options["outputs"] = self.rkt_block_outputs
        self._add_oxygen_modifier(self.reaktoro_options)
        self.reaktoro_options.update_with_user_options(self.config.reaktoro_options)

        self.precipitation_block = ReaktoroBlock(**self.reaktoro_options)

    def add_non_eq_reaktoro_chemistry(self):

        self.precipitation_reactor.non_eq_flow_mol_precipitate = Var(
            self.selected_precipitants,
            initialize=1,
            bounds=(None, None),
            units=pyunits.mol / pyunits.s,
        )
        self.precipitation_reactor.non_eq_efficacy = Var(
            self.selected_precipitants,
            initialize=0.9,
            units=pyunits.dimensionless,
        )
        self.precipitation_reactor.eq_pH = Var(
            initialize=7,
            units=pyunits.dimensionless,
        )
        self.precipitation_reactor.non_eq_efficacy.fix()
        solvents = self.config.viable_reagents.create_solvent_constraint(
            self.precipitation_reactor, self.precipitation_reactor.flow_mol_reagent
        )
        reagents = {}
        reagents_and_solids = {}

        for r in self.selected_reagents:
            reagents[r] = self.precipitation_reactor.flow_mol_reagent[r]
            reagents_and_solids[r] = self.precipitation_reactor.flow_mol_reagent[r]

        for precip in self.selected_precipitants:
            reagents_and_solids[f"precipitation_{precip}"] = (
                self.precipitation_reactor.flow_mol_precipitate[precip]
            )
            self.precipitation_reactor.flow_mol_precipitate[precip].unfix()
        if solvents is not None:
            for solvent in solvents:
                reagents[solvent] = self.precipitation_reactor.flow_mol_solvent[solvent]
                reagents_and_solids[solvent] = (
                    self.precipitation_reactor.flow_mol_solvent[solvent]
                )

        self.non_eq_rkt_outputs = {
            (
                "pH",
                None,
            ): self.precipitation_reactor.pH["outlet"]
        }
        if self.config.track_pE:
            self.non_eq_rkt_outputs[("pE", None)] = self.precipitation_reactor.pE[
                "outlet"
            ]
        self.eq_rkt_outputs = {("pH", None): self.precipitation_reactor.eq_pH}
        if self.config.add_alkalinity:
            self.precipitation_reactor.alkalinity = Var(
                initialize=1,
                units=pyunits.mg / pyunits.L,
                doc="Alkalinity (mg/L as CaCO3)",
            )
            self.non_eq_rkt_outputs[("alkalinityAsCaCO3", None)] = (
                self.precipitation_reactor.alkalinity
            )
        chem_modifier_for_solids = (
            self.config.viable_reagents.get_reaktoro_chemistry_modifiers()
        )
        for (
            phase,
            obj,
        ) in self.precipitation_reactor.flow_mol_precipitate.items():
            self.eq_rkt_outputs[("speciesAmount", phase)] = (
                self.precipitation_reactor.non_eq_flow_mol_precipitate[phase]
            )
            # self.non_eq_rkt_outputs[("scalingTendency", phase)] = (
            #     self.precipitation_reactor.scaling_tendency["non_eq_reactor", phase]
            # )
            # self.precipitation_reactor.scaling_tendency["maximum", phase].fix(1)
            chem_modifier_for_solids[f"precipitation_{phase}"] = (
                self.selected_precipitants[phase]["reaktoro_modifier"]
            )
        chem_modifiers = self.config.viable_reagents.get_reaktoro_chemistry_modifiers()
        reaktoro_options = ReaktoroOptionsContainer()
        reaktoro_options.system_state_option(
            "temperature",
            self.precipitation_reactor.dissolution_reactor.properties_in[0].temperature,
        )
        reaktoro_options.system_state_option(
            "pressure",
            self._get_reaktoro_pressure(),
        )
        reaktoro_options.system_state_option(
            "pH", self.precipitation_reactor.pH["inlet"]
        )
        if self.config.track_pE:
            reaktoro_options.system_state_option(
                "pE", self.precipitation_reactor.pE["inlet"]
            )
        reaktoro_options["mineral_phase"] = {
            "phase_components": list(self.selected_precipitants.keys())
        }
        reaktoro_options.aqueous_phase_option(
            "composition",
            self.precipitation_reactor.dissolution_reactor.properties_in[
                0
            ].flow_mol_phase_comp,
        )
        reaktoro_options["register_new_chemistry_modifiers"] = (
            self._add_oxygen_dose_to_reaktoro(reagents, chem_modifiers, None)
        )
        reaktoro_options["chemistry_modifier"] = reagents
        reaktoro_options["outputs"] = self.eq_rkt_outputs
        self._add_oxygen_modifier(reaktoro_options)
        reaktoro_options.update_with_user_options(self.config.reaktoro_options)

        self.eq_precipitation_block = ReaktoroBlock(**reaktoro_options)

        non_eq_reaktoro_options = ReaktoroOptionsContainer()
        non_eq_reaktoro_options.system_state_option(
            "temperature",
            self.precipitation_reactor.dissolution_reactor.properties_in[0].temperature,
        )
        non_eq_reaktoro_options.system_state_option(
            "pressure",
            self._get_reaktoro_pressure(),
        )
        non_eq_reaktoro_options.system_state_option(
            "pH", self.precipitation_reactor.pH["inlet"]
        )
        if self.config.track_pE:
            non_eq_reaktoro_options.system_state_option(
                "pE", self.precipitation_reactor.pE["inlet"]
            )
        non_eq_reaktoro_options.aqueous_phase_option(
            "composition",
            self.precipitation_reactor.dissolution_reactor.properties_in[
                0
            ].flow_mol_phase_comp,
        )
        non_eq_reaktoro_options["register_new_chemistry_modifiers"] = (
            self._add_oxygen_dose_to_reaktoro(
                reagents_and_solids, chem_modifier_for_solids, self.non_eq_rkt_outputs
            )
        )
        non_eq_reaktoro_options["chemistry_modifier"] = reagents_and_solids
        non_eq_reaktoro_options["outputs"] = self.non_eq_rkt_outputs
        self._add_oxygen_modifier(non_eq_reaktoro_options)
        non_eq_reaktoro_options.update_with_user_options(self.config.reaktoro_options)

        self.non_eq_precipitation_block = ReaktoroBlock(**non_eq_reaktoro_options)

        @self.precipitation_reactor.Constraint(self.selected_precipitants)
        def precipitation_limited_reaction(fs, phase):
            return (
                fs.non_eq_flow_mol_precipitate[phase] * fs.non_eq_efficacy[phase]
                == fs.flow_mol_precipitate[phase]
            )

    def set_fixed_operation(self):

        initial_dose = 20 / 1000 / len(self.selected_reagents)  # 10 ppm
        for reagent, options in self.selected_reagents.items():
            self.precipitation_reactor.reagent_dose[reagent].fix(initial_dose)
            if options["max_dose"] is not None:
                self.precipitation_reactor.reagent_dose[reagent].setub(
                    options["max_dose"] / 1000
                )
            if options["min_dose"] is not None:
                self.precipitation_reactor.reagent_dose[reagent].setlb(
                    options["min_dose"] / 1000
                )

            self.precipitation_reactor.flow_mol_reagent[reagent].setlb(0)

        if self._has_oxygen_dosing():
            self.oxygen_dose.value = self._estimate_oxygen_dose()
            if self._has_oxygen_target():
                # dose is solved for to meet target dissolved O2
                self.oxygen_dose.unfix()
                self.dissolved_oxygen_target.fix()
            else:
                self.oxygen_dose.fix()
        if self.config.equilibrate_with_atmosphere:
            self._get_first_control_volume().properties_out[0].pressure.fix(
                self.config.atmospheric_pressure
            )
        self.precipitation_reactor.waste_mass_frac_precipitate.fix(0.2)
        for phase, ion in self.precipitation_reactor.separator.waste_state[
            0.0
        ].flow_mass_phase_comp:
            self.precipitation_reactor.separator.waste_state[0.0].flow_mass_phase_comp[
                phase, ion
            ].setlb(None)
            self.precipitation_reactor.separator.waste_state[0.0].flow_mol_phase_comp[
                phase, ion
            ].setlb(None)
        for precip in self.selected_precipitants.keys():
            self.precipitation_reactor.flow_mol_precipitate[precip].setlb(0)
            self.precipitation_reactor.flow_mass_precipitate[precip].setlb(None)
            if self.config.add_reaktoro_chemistry == False:
                self.precipitation_reactor.flow_mol_precipitate[precip].fix(1e-5)
            if self.config.add_non_eq_reaktoro_chemistry:
                self.precipitation_reactor.precipitation_limited_reaction.deactivate()

    def set_optimization_operation(self):
        """if we have reaktoro chemistry, we need to unfix the precipitate flow and reagent addition"""
        if (
            self.config.add_reaktoro_chemistry
            or self.config.add_non_eq_reaktoro_chemistry
        ):
            for phase, data in self.selected_precipitants.items():
                self.precipitation_reactor.flow_mol_precipitate[phase].unfix()
                self.precipitation_reactor.flow_mass_precipitate[phase].unfix()
            for reagent, options in self.selected_reagents.items():
                self.precipitation_reactor.reagent_dose[reagent].unfix()

    def scale_before_initialization(self, **kwargs):
        # TODO: Identify better auto scaling factors for dose/precipitation
        # generally it appears using the smallest does step is a good scaling factor
        # but it might change depending on chemicals being added.
        dose_scale = 1 / 0.001  # step size of ppm (or 0.001 kg/m3)
        reagent_ions = {}
        for reagent, options in self.selected_reagents.items():
            # use mol flow, as thats what will be propagated by default via mcas
            mass_flow_scale = dose_scale / (
                self.config.default_property_package._default_scaling_factors[
                    "flow_mol_phase_comp", ("Liq", "H2O")
                ]
                / value(self.config.default_property_package.mw_comp["H2O"])
            )
            iscale.set_scaling_factor(
                self.precipitation_reactor.flow_mass_reagent[reagent],
                mass_flow_scale,
            )
            mol_scale = mass_flow_scale * value(
                pyunits.convert(
                    self.config.viable_reagents[reagent]["mw"],
                    pyunits.kg / pyunits.mol,
                )
            )
            for ion, stoich in self.config.viable_reagents[reagent][
                "dissolution_stoichiometric"
            ].items():
                if ion in reagent_ions and reagent_ions[ion] < mol_scale / stoich:
                    # if we already have this ion, we want to use the largest scale
                    reagent_ions[ion] = mol_scale / stoich
                else:
                    reagent_ions[ion] = mol_scale / stoich
            iscale.set_scaling_factor(
                self.precipitation_reactor.flow_mol_reagent[reagent],
                mol_scale,
            )
            iscale.set_scaling_factor(
                self.precipitation_reactor.reagent_dose[reagent], dose_scale
            )
            vol_scale = 1 / (
                (1 / mass_flow_scale)
                / self.precipitation_reactor.density_reagent[reagent].value
            )
            iscale.set_scaling_factor(
                self.precipitation_reactor.flow_vol_reagent[reagent],
                vol_scale,
            )
        for precip in self.selected_precipitants.keys():
            scales = []
            # use scale for ion and add scale from added chemicals

            for ion, stoich in self.selected_precipitants[precip][
                "precipitation_stoichiometric"
            ].items():
                sc = (
                    self.config.default_property_package._default_scaling_factors[
                        "flow_mol_phase_comp", ("Liq", ion)
                    ]
                    / stoich
                )
                if ion in reagent_ions:
                    # the dose scale is for ppm, assume we adding 1000 ppm on average
                    # this says that system has x amount of ion + 1000 ppm from reagent ion
                    # This could also be related to maximum chemical dose, but we assume its about 1000 ppm
                    sc = (sc**2 + (reagent_ions[ion] / 1000) ** 2) ** 0.5
                scales.append(sc)
            # want maximum scale for limiting ion
            precip_scale = max(scales)
            mol_precip_scale = precip_scale
            mass_precip_scale = precip_scale / value(
                value(
                    pyunits.convert(
                        self.config.viable_precipitants[precip]["mw"],
                        pyunits.kg / pyunits.mol,
                    )
                )
            )
            iscale.set_scaling_factor(
                self.precipitation_reactor.flow_mass_precipitate[precip],
                mass_precip_scale,
            )

            iscale.set_scaling_factor(
                self.precipitation_reactor.flow_mol_precipitate[precip],
                mol_precip_scale,
            )
            if self.config.add_non_eq_reaktoro_chemistry:
                iscale.set_scaling_factor(
                    self.precipitation_reactor.non_eq_flow_mol_precipitate[precip],
                    mol_precip_scale,
                )
                iscale.set_scaling_factor(
                    self.precipitation_reactor.non_eq_efficacy[precip], 1
                )
                iscale.constraint_scaling_transform(
                    self.precipitation_reactor.precipitation_limited_reaction[precip],
                    mol_precip_scale,
                )
        if self.config.default_costing_package is not None:
            scu.calculate_scale_from_dependent_vars(
                self.precipitation_reactor.costing.capital_cost,
                self.precipitation_reactor.costing.capital_cost_constraint,
                [
                    self.precipitation_reactor.flow_mass_reagent[d]
                    for d in self.selected_reagents
                ],
            )
            for reagent in self.precipitation_reactor.reagent_cost:
                iscale.set_scaling_factor(
                    self.precipitation_reactor.reagent_cost[reagent], 10
                )
        if self._has_oxygen_dosing():
            self._scale_oxygen_dosing()
        iscale.set_scaling_factor(self.precipitation_reactor.pH, 1)
        if self.config.track_pE:
            iscale.set_scaling_factor(self.precipitation_reactor.pE, 1)
        if self.config.add_non_eq_reaktoro_chemistry:
            iscale.set_scaling_factor(self.precipitation_reactor.eq_pH, 1)
        if (
            self.config.add_reaktoro_chemistry
            or self.config.add_non_eq_reaktoro_chemistry
        ):
            self.config.viable_reagents.scale_solvent_vars_and_constraints(
                self.precipitation_reactor
            )
            if self.config.add_alkalinity:
                iscale.set_scaling_factor(self.precipitation_reactor.alkalinity, 1)
        else:
            iscale.constraint_scaling_transform(self.eq_outlet_pH, 1)
            if self.config.track_pE:
                iscale.constraint_scaling_transform(self.eq_outlet_pE, 1)
        if self.config.add_hardness:
            iscale.set_scaling_factor(self.precipitation_reactor.hardness["Ca"], 1)
            iscale.set_scaling_factor(self.precipitation_reactor.hardness["Mg"], 1)
            iscale.set_scaling_factor(self.precipitation_reactor.hardness["Total"], 1)
            iscale.constraint_scaling_transform(
                self.precipitation_reactor.eq_hardness["Ca"], 1
            )
            iscale.constraint_scaling_transform(
                self.precipitation_reactor.eq_hardness["Mg"], 1
            )
            iscale.constraint_scaling_transform(
                self.precipitation_reactor.eq_hardness["Total"], 1
            )

    def _scale_oxygen_dosing(self):
        # nominal flow volume (m3/s) from default H2O scaling
        flow_vol = (
            1
            / self.config.default_property_package._default_scaling_factors[
                "flow_mol_phase_comp", ("Liq", "H2O")
            ]
            * 18.015e-3
            / 1000
        )

        def flow_mol_scale(dose_mg_L):
            # mg/L = g/m3 -> mol/s
            return 1 / (dose_mg_L * flow_vol / 31.998)

        dose = self._estimate_oxygen_dose()
        iscale.set_scaling_factor(self.oxygen_dose, 1 / dose)
        iscale.set_scaling_factor(self.flow_mol_O2_added, flow_mol_scale(dose))
        iscale.constraint_scaling_transform(
            self.eq_flow_mol_O2_added, flow_mol_scale(dose)
        )
        if self._has_oxygen_target():
            target = max(self._to_mg_per_L(self.config.dissolved_oxygen_target), 0.1)
            iscale.set_scaling_factor(self.dissolved_oxygen_target, 1 / target)
            iscale.set_scaling_factor(
                self.flow_mol_dissolved_O2_out, flow_mol_scale(target)
            )
            iscale.constraint_scaling_transform(
                self.eq_dissolved_oxygen_target, 1 / target
            )

    def _initialize_oxygen_dose(self):
        # inlet state is known now, update dose estimate
        dose = self._estimate_oxygen_dose()
        if not self.oxygen_dose.fixed:
            self.oxygen_dose.value = dose
        self.flow_mol_O2_added.value = value(
            pyunits.convert(
                self.oxygen_dose
                * self._get_first_control_volume()
                .properties_in[0]
                .flow_vol_phase["Liq"]
                / self._O2_mw,
                to_units=pyunits.mol / pyunits.s,
            )
        )

    def initialize_unit(self, **kwargs):
        if self._has_oxygen_dosing():
            self._initialize_oxygen_dose()
        for phase, data in self.selected_precipitants.items():
            # assume that only fraction of ions will actually precipitate
            flow = (
                self.precipitation_reactor.inlet.flow_mol_phase_comp[
                    0.0, "Liq", data["primary_ion"]
                ].value
                * 0.0001
            )
            self.precipitation_reactor.flow_mol_precipitate[phase].fix(flow)
        self.precipitation_reactor.initialize()
        if self.config.add_reaktoro_chemistry:
            self.precipitation_block.initialize()
            self.precipitation_block.display_jacobian_scaling()
            self.precipitation_reactor.initialize()
            for phase, data in self.selected_precipitants.items():
                self.precipitation_reactor.flow_mol_precipitate[phase].unfix()
                self.precipitation_reactor.flow_mass_precipitate[phase].unfix()

        elif self.config.add_non_eq_reaktoro_chemistry:
            self.eq_precipitation_block.initialize()
            self.eq_precipitation_block.display_jacobian_scaling()

            for phase in self.selected_precipitants:

                self.precipitation_reactor.flow_mol_precipitate[phase].value = (
                    self.precipitation_reactor.non_eq_flow_mol_precipitate[phase].value
                    * self.precipitation_reactor.non_eq_efficacy[phase].value
                )
            self.non_eq_precipitation_block.initialize()
            self.non_eq_precipitation_block.display_jacobian_scaling()
            self.precipitation_reactor.initialize()
            for phase, data in self.selected_precipitants.items():
                self.precipitation_reactor.flow_mol_precipitate[phase].unfix()
                self.precipitation_reactor.flow_mass_precipitate[phase].unfix()
                self.precipitation_reactor.non_eq_flow_mol_precipitate[phase].unfix()
                self.precipitation_reactor.precipitation_limited_reaction.activate()

    def get_model_state_dict(self):
        def get_ion_comp(stream, pH, pE=None):
            data_dict = OrderedDict()
            data_dict["Mass flow of H2O"] = stream.flow_mass_phase_comp["Liq", "H2O"]
            for phase, ion in stream.conc_mass_phase_comp:
                if ion != "H2O":
                    data_dict[ion] = stream.conc_mass_phase_comp[phase, ion]
            data_dict["pH"] = pH
            if pE is not None:
                data_dict["pE"] = pE
            data_dict["Temperature"] = stream.temperature
            data_dict["Pressure"] = stream.pressure
            return data_dict

        def get_pe(port):
            if self.config.track_pE:
                return self.precipitation_reactor.pE[port]
            else:
                return None

        unit_dofs = degrees_of_freedom(self)

        treated_state = get_ion_comp(
            self.precipitation_reactor.precipitation_reactor.properties_out[0],
            self.precipitation_reactor.pH["outlet"],
            get_pe("outlet"),
        )

        if (
            self.config.add_alkalinity != False
            and self.precipitation_reactor.find_component("alkalinity") is not None
        ):
            treated_state["Alkalinity (mg/L as CaCO3)"] = (
                self.precipitation_reactor.alkalinity
            )
        if self.config.add_hardness:
            treated_state["Ca hardness (mg/L as CaCO3)"] = (
                self.precipitation_reactor.hardness["Ca"]
            )
            treated_state["Mg hardness (mg/L as CaCO3)"] = (
                self.precipitation_reactor.hardness["Mg"]
            )
            treated_state["Total hardness (mg/L as CaCO3)"] = (
                self.precipitation_reactor.hardness["Total"]
            )
        model_state_dict = {
            "Model": {"DOFs": unit_dofs},
            "Inlet state": get_ion_comp(
                self.precipitation_reactor.dissolution_reactor.properties_in[0],
                self.precipitation_reactor.pH["inlet"],
                get_pe("inlet"),
            ),
            "Chemical dosing:": self.precipitation_reactor.reagent_dose,
            "Chemical mass flow:": self.precipitation_reactor.flow_mass_reagent,
            "Chemical flow  volume:": self.precipitation_reactor.flow_vol_reagent,
            "Solids formed:": self.precipitation_reactor.flow_mass_precipitate,
            "Solids formed (mol basis):": self.precipitation_reactor.flow_mol_precipitate,
            "Sludge formed": self.precipitation_reactor.total_sludge_product,
            "Treated state": treated_state,
            "Waste state": get_ion_comp(
                self.precipitation_reactor.separator.waste_state[0],
                self.precipitation_reactor.pH["outlet"],
                get_pe("outlet"),
            ),
        }
        if self.config.dissolve_oxygen_in_softening:
            model_state_dict["Treated state"][
                "O2 fugacity (bar)"
            ] = self.precipitation_reactor.O2_fugacity
        if self._has_oxygen_dosing():
            model_state_dict["Treated state"]["O2 dose (mg/L)"] = self.oxygen_dose
            if self._has_oxygen_target():
                model_state_dict["Treated state"][
                    "Dissolved O2 (mg/L)"
                ] = self.dissolved_oxygen_out
        if hasattr(self, "rkt_block_outputs"):
            model_state_dict["Reaktoro outputs"] = self.rkt_block_outputs
        if hasattr(self, "eq_rkt_outputs"):
            model_state_dict["Equilibrium rkt outputs"] = self.eq_rkt_outputs
            model_state_dict["Non-equilibrium rkt outputs"] = self.non_eq_rkt_outputs
            model_state_dict["Reaktoro precipitation efficiency"] = (
                self.precipitation_reactor.non_eq_efficacy
            )
        if self.config.default_costing_package is not None:
            model_state_dict["Costs"] = {
                "Capital cost": self.precipitation_reactor.costing.capital_cost
            }
            for reagent in self.precipitation_reactor.flow_mass_reagent:
                model_state_dict[f"Costs"][f"Reagent {reagent} cost"] = (
                    self.config.default_costing_package.aggregate_flow_costs[
                        f"{self.name}_reagent_{reagent}".replace(".", "_")
                    ]
                )

        return model_state_dict
