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

"""Minimal extension of WaterTAP ReverseOsmosis1D that works with both mass and
molar basis property packages (e.g. MCAS with flow_mol_phase_comp state vars).

WaterTAP RO assumes the property package material flow terms are on mass basis:
    - feed side mass_transfer_term is compared to mass transfer (kg/s/m) and mass flux
    - membrane channel and permeate initialization expect flow_mass_phase_comp state vars

Here we override only the methods that need to change, following the approach used in
WaterTAP StoichiometricReactor, mass transfer terms are converted with mw_comp when
the property package uses molar basis.

Optionally (config charge_balance), electroneutrality is enforced at every node instead
of only on the mixed permeate (WaterTAP default):
    - permeate: sum_j z_j * flux_j / mw_j = 0 at each node, closed by a free per node
      permeability B_balance[t, x, ion] of the balancing ion(s)
    - membrane interface: sum_j z_j * c_int_j / mw_j = 0 at each node, replacing the
      concentration polarization equation of one balancing ion
Charge balance modes:
    {"ion": "Cl_-"}: single balancing ion, its B absorbs the full charge imbalance
    {"cation": "Na_+", "anion": "Cl_-", "ratio": 1.0}: cation/anion pair that share
        the charge correction, so neither ion is driven to very high transport.
        Each ion starts from its B_comp, and the charge flux correction
        q_j = z_j * (B_balance_j - B_comp_j) * (c_int_j - c_perm_j) / mw_j
        is split as q_cation = ratio * q_anion at each node (ratio = 1: half of the
        imbalance is fixed by adding/removing cation, half by removing/adding anion).
        Interface neutrality replaces the anion polarization equation.
"""

from copy import deepcopy

from pyomo.environ import (
    Var,
    NonNegativeReals,
    value,
    check_optimal_termination,
    units as pyunits,
)
from pyomo.common.config import ConfigValue
from idaes.core import declare_process_block_class, MaterialFlowBasis
from idaes.core.util import scaling as iscale
from idaes.core.util.exceptions import ConfigurationError, InitializationError
import idaes.logger as idaeslog

from watertap.core.solvers import get_solver
from watertap.core.membrane_channel1d import MembraneChannel1DBlockData
from watertap.unit_models.reverse_osmosis_1D import (
    ReverseOsmosis1DData,
    ConcentrationPolarizationType,
)
from watertap.unit_models.reverse_osmosis_base import TransportModel

__author__ = "Alexander V. Dudchenko"

_MASS_FLOW = "flow_mass_phase_comp"
_MOL_FLOW = "flow_mol_phase_comp"


def _is_molar_basis(property_package):
    """checks if property package material flow terms are on molar basis"""
    basis = getattr(property_package.config, "material_flow_basis", None)
    return basis == MaterialFlowBasis.molar


def _rename_key(state_args, old_key, new_key):
    """returns copy of state args with old_key renamed to new_key"""
    state_args = deepcopy(state_args)
    if old_key in state_args:
        state_args[new_key] = state_args.pop(old_key)
    return state_args


def _get_port_state_args(state_block):
    """builds state args from state block port members (same as WaterTAP default)"""
    state_args = {}
    state_dict = state_block.define_port_members()
    for k in state_dict.keys():
        if state_dict[k].is_indexed():
            state_args[k] = {}
            for m in state_dict[k].keys():
                state_args[k][m] = state_dict[k][m].value
        else:
            state_args[k] = state_dict[k].value
    return state_args


@declare_process_block_class("MCASMembraneChannel1DBlock")
class MCASMembraneChannel1DBlockData(MembraneChannel1DBlockData):
    """Membrane channel that can initialize with molar basis property packages.

    WaterTAP state arg guesses only scale material flows, so for molar basis we
    rename flow_mol_phase_comp to flow_mass_phase_comp, use WaterTAP methods, and
    rename back."""

    def _get_state_args(self, initialize_guess, state_args):
        if not _is_molar_basis(self.config.property_package):
            return super()._get_state_args(initialize_guess, state_args)
        if state_args is None:
            source = self.properties[
                self.flowsheet().config.time.first(), self.length_domain.first()
            ]
            state_args = _get_port_state_args(source)
        state_args = super()._get_state_args(
            initialize_guess, _rename_key(state_args, _MOL_FLOW, _MASS_FLOW)
        )
        return {
            key: _rename_key(args, _MASS_FLOW, _MOL_FLOW)
            for key, args in state_args.items()
        }

    def _get_state_args_interface(self, initialize_guess, prop_in, prop_out):
        if not _is_molar_basis(self.config.property_package):
            return super()._get_state_args_interface(
                initialize_guess, prop_in, prop_out
            )
        state_args = super()._get_state_args_interface(
            initialize_guess,
            _rename_key(prop_in, _MOL_FLOW, _MASS_FLOW),
            _rename_key(prop_out, _MOL_FLOW, _MASS_FLOW),
        )
        return _rename_key(state_args, _MASS_FLOW, _MOL_FLOW)


@declare_process_block_class("ReverseOsmosis1DMCAS")
class ReverseOsmosis1DMCASData(ReverseOsmosis1DData):
    """ReverseOsmosis1D that supports mass and molar basis property packages"""

    CONFIG = ReverseOsmosis1DData.CONFIG()
    CONFIG.declare(
        "charge_balance",
        ConfigValue(
            default=None,
            domain=dict,
            description="Per node electroneutrality",
            doc="""Enforces electroneutrality at every node (permeate and membrane
    interface) instead of only on the mixed permeate.
    **default** - None (WaterTAP mixed permeate electroneutrality)
    **Valid values:** {
    **{"ion": ion}** - single balancing ion with free per node B,
    **{"cation": cation, "anion": anion, "ratio": float}** - balancing pair with
    free per node B that share the charge correction, cation charge correction =
    ratio * anion charge correction}""",
        ),
    )

    def build(self):
        super().build()
        # WaterTAP solute flux/recovery lower bounds (1e-8 kg/m2/s, 1e-5) are set
        # for NaCl, minor ions with low B (e.g. SO4, Ca, Mg) go below them
        solute_set = self.config.property_package.solute_set
        for (t, x, p, j), v in self.flux_mass_phase_comp.items():
            if j in solute_set:
                v.setlb(0)
        for (t, p, j), v in self.recovery_mass_phase_comp.items():
            if j in solute_set:
                v.setlb(0)
        if self._is_molar():
            # WaterTAP rescales permeate flow_mass_phase_comp, on molar basis these
            # are built on demand, build them now so property package scales them
            for sb in (self.permeate_side, self.mixed_permeate):
                for blk in sb.values():
                    blk.flow_mass_phase_comp[...]
            # permeate state at first element is not used by RO model (no active
            # constraints on it in WaterTAP), deactivate mass to mol constraint
            # so it does not add unconstrained mol flows
            for t in self.flowsheet().config.time:
                blk = self.permeate_side[t, self.first_element]
                if blk.find_component("eq_flow_mass_phase_comp") is not None:
                    blk.eq_flow_mass_phase_comp.deactivate()
        if self.config.charge_balance is not None:
            self._add_charge_balance()

    # ----------------------------------------------------------------------
    # per node electroneutrality
    def _charge(self, j):
        return self.config.property_package.get_component(j).config.charge

    def _process_charge_balance_config(self):
        """validates charge_balance config, sets balancing ions, ion whose
        polarization equation is replaced by interface neutrality, and ratio"""
        cb = dict(self.config.charge_balance)
        pp = self.config.property_package
        ion_set = list(getattr(pp, "ion_set", []))
        if len(ion_set) < 2:
            raise ConfigurationError(
                f"{self.name} charge_balance requires a property package with ions"
            )
        if self.config.transport_model != TransportModel.SD:
            raise ConfigurationError(
                f"{self.name} charge_balance is only supported with SD transport model"
            )

        def _check_ion(ion, sign=None):
            if ion not in ion_set:
                raise ValueError(
                    f"{self.name} charge balance ion {ion} is not in ion set {ion_set}"
                )
            z = self._charge(ion)
            if z == 0 or (sign is not None and z * sign <= 0):
                kind = {None: "charged", 1: "a cation", -1: "an anion"}[sign]
                raise ValueError(
                    f"{self.name} charge balance ion {ion} (charge {z}) must be {kind}"
                )

        if set(cb.keys()) == {"ion"}:
            _check_ion(cb["ion"])
            self._balance_ions = [cb["ion"]]
            self._balance_pair = None
            self._interface_balance_ion = cb["ion"]
        elif set(cb.keys()) in ({"cation", "anion"}, {"cation", "anion", "ratio"}):
            _check_ion(cb["cation"], 1)
            _check_ion(cb["anion"], -1)
            ratio = cb.get("ratio", 1.0)
            if not ratio > 0:
                raise ValueError(
                    f"{self.name} charge balance ratio must be > 0, got {ratio}"
                )
            self._balance_ions = [cb["cation"], cb["anion"]]
            self._balance_pair = (cb["cation"], cb["anion"], ratio)
            self._interface_balance_ion = cb["anion"]
        else:
            raise ValueError(
                f"{self.name} charge_balance must be {{'ion': ion}} or "
                f"{{'cation': ion, 'anion': ion, 'ratio': float}}, got {cb}"
            )

    def _add_charge_balance(self):
        """adds per node permeate and interface electroneutrality"""
        self._process_charge_balance_config()
        pp = self.config.property_package
        time = self.flowsheet().config.time
        ion_set = pp.ion_set
        units_meta = pp.get_metadata().get_derived_units

        # mixed permeate neutrality follows from per node neutrality
        if hasattr(self, "eq_electroneutrality_permeate"):
            self.eq_electroneutrality_permeate.deactivate()

        self.B_balance = Var(
            time,
            self.difference_elements,
            self._balance_ions,
            initialize=lambda b, t, x, j: value(b.B_comp[t, j]),
            bounds=(0, 1e-3),
            domain=NonNegativeReals,
            units=units_meta("length") * units_meta("time") ** -1,
            doc="Per node solute permeability coeff. of charge balancing ion(s)",
        )

        # balancing ion flux uses per node B instead of B_comp
        for t in time:
            for x in self.difference_elements:
                for j in self._balance_ions:
                    self.eq_flux_mass[t, x, "Liq", j].deactivate()

        @self.Constraint(
            time,
            self.difference_elements,
            self._balance_ions,
            doc="Charge balancing ion mass flux using SD model with per node B",
        )
        def eq_flux_mass_balance(b, t, x, j):
            prop_perm = b.permeate_side[t, x]
            interface = b.feed_side.properties_interface[t, x]
            return b.flux_mass_phase_comp[t, x, "Liq", j] == b.B_balance[t, x, j] * (
                interface.conc_mass_phase_comp["Liq", j]
                - prop_perm.conc_mass_phase_comp["Liq", j]
            )

        @self.Constraint(
            time,
            self.difference_elements,
            doc="Electroneutrality of permeate at each node",
        )
        def eq_electroneutrality_permeate_node(b, t, x):
            return 0 == sum(
                b._charge(j) * b.flux_mass_phase_comp[t, x, "Liq", j] / pp.mw_comp[j]
                for j in ion_set
            )

        if self._balance_pair is not None:
            cation, anion, ratio = self._balance_pair
            self.charge_balance_ratio = Var(
                initialize=ratio,
                domain=NonNegativeReals,
                units=pyunits.dimensionless,
                doc="Ratio of cation to anion charge flux correction of balancing pair",
            )
            self.charge_balance_ratio.fix(ratio)

            @self.Expression(
                time,
                self.difference_elements,
                self._balance_ions,
                doc="Charge flux correction of balancing ion relative to B_comp",
            )
            def charge_flux_correction(b, t, x, j):
                interface = b.feed_side.properties_interface[t, x]
                prop_perm = b.permeate_side[t, x]
                return (
                    b._charge(j)
                    * (b.B_balance[t, x, j] - b.B_comp[t, j])
                    * (
                        interface.conc_mass_phase_comp["Liq", j]
                        - prop_perm.conc_mass_phase_comp["Liq", j]
                    )
                    / pp.mw_comp[j]
                )

            @self.Constraint(
                time,
                self.difference_elements,
                doc="Split of charge correction between cation and anion",
            )
            def eq_charge_balance_split(b, t, x):
                return (
                    b.charge_flux_correction[t, x, cation]
                    == b.charge_balance_ratio * b.charge_flux_correction[t, x, anion]
                )

        self._interface_neutrality = (
            self.config.concentration_polarization_type
            == ConcentrationPolarizationType.calculated
        )
        # with no CP interface equals bulk, with fixed cp_modulus the user sets the
        # interface, so interface neutrality is only built with calculated CP
        if self._interface_neutrality:
            for t in time:
                for x in self.difference_elements:
                    self.eq_concentration_polarization[
                        t, x, self._interface_balance_ion
                    ].deactivate()

            @self.Constraint(
                time,
                self.difference_elements,
                doc="Electroneutrality at membrane interface at each node",
            )
            def eq_electroneutrality_interface_node(b, t, x):
                interface = b.feed_side.properties_interface[t, x]
                return 0 == sum(
                    b._charge(j)
                    * interface.conc_mass_phase_comp["Liq", j]
                    / pp.mw_comp[j]
                    for j in ion_set
                )

    def _set_charge_balance_active(self, active):
        """toggles between per node neutrality (active) and fixed B_balance with
        WaterTAP polarization equations (used to pre-solve in initialization)"""
        time = self.flowsheet().config.time
        if active:
            self.B_balance.unfix()
        else:
            for (t, x, j), v in self.B_balance.items():
                v.fix(value(self.B_comp[t, j]))
        cons = [self.eq_electroneutrality_permeate_node]
        if self._balance_pair is not None:
            cons.append(self.eq_charge_balance_split)
        if self._interface_neutrality:
            cons.append(self.eq_electroneutrality_interface_node)
        for c in cons:
            c.activate() if active else c.deactivate()
        if self._interface_neutrality:
            for t in time:
                for x in self.difference_elements:
                    cp = self.eq_concentration_polarization[
                        t, x, self._interface_balance_ion
                    ]
                    cp.deactivate() if active else cp.activate()

    def initialize_build(
        self,
        initialize_guess=None,
        state_args=None,
        outlvl=idaeslog.NOTSET,
        solver=None,
        optarg=None,
        initialization_degrees_of_freedom=0,
    ):
        """WaterTAP initialization with charge balance off (B_balance fixed at
        B_comp, polarization equations for all ions), then solve with per node
        neutrality"""
        if self.config.charge_balance is None:
            return super().initialize_build(
                initialize_guess=initialize_guess,
                state_args=state_args,
                outlvl=outlvl,
                solver=solver,
                optarg=optarg,
                initialization_degrees_of_freedom=initialization_degrees_of_freedom,
            )
        init_log = idaeslog.getInitLogger(self.name, outlvl, tag="unit")
        solve_log = idaeslog.getSolveLogger(self.name, outlvl, tag="unit")
        self._set_charge_balance_active(False)
        try:
            super().initialize_build(
                initialize_guess=initialize_guess,
                state_args=state_args,
                outlvl=outlvl,
                solver=solver,
                optarg=optarg,
                initialization_degrees_of_freedom=initialization_degrees_of_freedom,
            )
        finally:
            self._set_charge_balance_active(True)
        init_log.info_high("Initialization Step 3 (charge balance) started")
        # fix inlet state while solving with charge balance (as in WaterTAP init)
        fixed_inlet = []
        for var in self.inlet.vars.values():
            for vd in var.values():
                if not vd.fixed:
                    vd.fix()
                    fixed_inlet.append(vd)
        try:
            opt = get_solver(solver, optarg)
            with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
                res = opt.solve(self, tee=slc.tee)
        finally:
            for vd in fixed_inlet:
                vd.unfix()
        init_log.info(
            "Initialization with charge balance Complete: {}".format(
                idaeslog.condition(res)
            )
        )
        if not check_optimal_termination(res):
            raise InitializationError(
                f"Unit model {self.name} failed to initialize with charge balance"
            )

    def _is_molar(self):
        return _is_molar_basis(self.config.property_package)

    def _material_to_mass(self, j):
        """factor that converts material flow terms to mass flow terms"""
        if self._is_molar():
            return self.config.property_package.mw_comp[j]
        return 1

    def _add_feed_side_membrane_channel_and_geometry(self):
        # same as WaterTAP, but uses membrane channel that supports molar basis
        self._process_config()
        self.feed_side = MCASMembraneChannel1DBlock(
            dynamic=self.config.dynamic,
            has_holdup=self.config.has_holdup,
            area_definition=self.config.area_definition,
            property_package=self.config.property_package,
            property_package_args=self.config.property_package_args,
            transformation_method=self.config.transformation_method,
            transformation_scheme=self.config.transformation_scheme,
            finite_elements=self.config.finite_elements,
            collocation_points=self.config.collocation_points,
        )
        self._add_length_and_width()
        self.feed_side.add_geometry(length_var=self.length, width_var=self.width)
        self._add_area(include_constraint=True)

    def _add_mass_transfer(self):
        """same as WaterTAP, but feed side mass_transfer_term is on property
        package material flow basis (mass or mol), mass_transfer_phase_comp and flux
        remain on mass basis"""
        units_meta = self.config.property_package.get_metadata().get_derived_units

        def mass_transfer_phase_comp_initialize(b, t, x, p, j):
            return value(
                self.feed_side.properties[t, x].get_material_flow_terms("Liq", j)
                * self._material_to_mass(j)
                * self.recovery_mass_phase_comp[t, "Liq", j]
            )

        self.mass_transfer_phase_comp = Var(
            self.flowsheet().config.time,
            self.difference_elements,
            self.config.property_package.phase_list,
            self.config.property_package.component_list,
            initialize=mass_transfer_phase_comp_initialize,
            bounds=(0.0, 1e6),
            domain=NonNegativeReals,
            units=units_meta("mass")
            * units_meta("time") ** -1
            * units_meta("length") ** -1,
            doc="Mass transfer to permeate",
        )

        # Mass transfer term equation (mass basis = material basis * mw)
        @self.Constraint(
            self.flowsheet().config.time,
            self.difference_elements,
            self.config.property_package.phase_list,
            self.config.property_package.component_list,
            doc="Mass transfer term",
        )
        def eq_mass_transfer_term(b, t, x, p, j):
            return b.mass_transfer_phase_comp[
                t, x, p, j
            ] == -b.feed_side.mass_transfer_term[t, x, p, j] * b._material_to_mass(j)

        # Feed and permeate-side mass transfer connection, both on material basis
        # --> Mp,j = Mf,transfer = Jj * W * L/n
        @self.Constraint(
            self.flowsheet().config.time,
            self.difference_elements,
            self.config.property_package.phase_list,
            self.config.property_package.component_list,
            doc="Mass transfer from feed to permeate",
        )
        def eq_connect_mass_transfer(b, t, x, p, j):
            return (
                b.permeate_side[t, x].get_material_flow_terms(p, j)
                == -b.feed_side.mass_transfer_term[t, x, p, j] * b.length / b.nfe
            )

        # Mass flux = feed mass transfer equation
        @self.Constraint(
            self.flowsheet().config.time,
            self.difference_elements,
            self.config.property_package.phase_list,
            self.config.property_package.component_list,
            doc="Mass transfer term",
        )
        def eq_mass_flux_equal_mass_transfer(b, t, x, p, j):
            return (
                b.flux_mass_phase_comp[t, x, p, j] * b.area
                == -b.feed_side.mass_transfer_term[t, x, p, j]
                * b._material_to_mass(j)
                * b.length
            )

        # Final permeate flow rate (of solvent and solute), material basis
        @self.Constraint(
            self.flowsheet().config.time,
            self.config.property_package.phase_list,
            self.config.property_package.component_list,
            doc="Permeate mass flow rates exiting unit",
        )
        def eq_permeate_production(b, t, p, j):
            return b.mixed_permeate[t].get_material_flow_terms(p, j) == sum(
                b.permeate_side[t, x].get_material_flow_terms(p, j)
                for x in b.difference_elements
            )

    def _get_state_args_permeate(self, initialize_guess, state_args):
        if not self._is_molar():
            return super()._get_state_args_permeate(initialize_guess, state_args)
        if state_args is None:
            source = self.feed_side.properties[
                self.flowsheet().config.time.first(), self.first_element
            ]
            state_args = _get_port_state_args(source)
        state_args = super()._get_state_args_permeate(
            initialize_guess, _rename_key(state_args, _MOL_FLOW, _MASS_FLOW)
        )
        return _rename_key(state_args, _MASS_FLOW, _MOL_FLOW)

    def calculate_scaling_factors(self):
        if self._is_molar():
            # WaterTAP scales mass_transfer_phase_comp and feed side
            # mass_transfer_term with same factor (from material flow terms), on
            # molar basis mass transfer is on mass basis, so set it first
            for (t, x, p, j), v in self.mass_transfer_phase_comp.items():
                sf = (
                    iscale.get_scaling_factor(
                        self.feed_side.properties[t, x].get_material_flow_terms(p, j)
                    )
                    / iscale.get_scaling_factor(self.feed_side.length)
                ) * value(self.nfe)
                if iscale.get_scaling_factor(v) is None:
                    iscale.set_scaling_factor(v, sf / value(self._material_to_mass(j)))
        super().calculate_scaling_factors()
        if self._is_molar():
            self._scale_molar_mass_transfer()
        if self.config.charge_balance is not None:
            self._scale_charge_balance()

    def _scale_charge_balance(self):
        pp = self.config.property_package
        for (t, x, j), v in self.B_balance.items():
            if iscale.get_scaling_factor(v) is None:
                iscale.set_scaling_factor(
                    v, iscale.get_scaling_factor(self.B_comp[t, j], default=1e8)
                )
        for (t, x, j), condata in self.eq_flux_mass_balance.items():
            iscale.constraint_scaling_transform(
                condata,
                iscale.get_scaling_factor(self.flux_mass_phase_comp[t, x, "Liq", j]),
            )
        # neutrality constraints scaled by charge weighted mol scale of the
        # interface balancing ion
        j_bal = self._interface_balance_ion
        z_bal = abs(self._charge(j_bal))
        mw_bal = value(pp.mw_comp[j_bal])
        for (t, x), condata in self.eq_electroneutrality_permeate_node.items():
            sf = iscale.get_scaling_factor(
                self.flux_mass_phase_comp[t, x, "Liq", j_bal]
            )
            iscale.constraint_scaling_transform(condata, sf * mw_bal / z_bal)
        if self._balance_pair is not None:
            # charge flux correction is on charge weighted mol flux scale
            cation = self._balance_pair[0]
            mw_cat = value(pp.mw_comp[cation])
            z_cat = abs(self._charge(cation))
            for (t, x), condata in self.eq_charge_balance_split.items():
                sf = iscale.get_scaling_factor(
                    self.flux_mass_phase_comp[t, x, "Liq", cation]
                )
                iscale.constraint_scaling_transform(condata, sf * mw_cat / z_cat)
        if self._interface_neutrality:
            for (t, x), condata in self.eq_electroneutrality_interface_node.items():
                sf = iscale.get_scaling_factor(
                    self.feed_side.properties_interface[t, x].conc_mass_phase_comp[
                        "Liq", j_bal
                    ],
                    default=1,
                )
                iscale.constraint_scaling_transform(condata, sf * mw_bal / z_bal)

    def _scale_molar_mass_transfer(self):
        # mass basis constraints, rescale with mass based scaling factors
        for (t, x, p, j), condata in self.eq_mass_transfer_term.items():
            iscale.constraint_scaling_transform(
                condata,
                iscale.get_scaling_factor(self.mass_transfer_phase_comp[t, x, p, j]),
            )
        for (t, x, p, j), condata in self.eq_mass_flux_equal_mass_transfer.items():
            sf_xfer = iscale.get_scaling_factor(
                self.feed_side.mass_transfer_term[t, x, p, j]
            ) / value(self._material_to_mass(j))
            sf_ell = iscale.get_scaling_factor(
                self.length, default=1 / value(self.length)
            )
            sf_A = iscale.get_scaling_factor(self.area, default=1 / value(self.area))
            iscale.set_scaling_factor(
                self.flux_mass_phase_comp[t, x, p, j], sf_xfer * sf_ell / sf_A
            )
            iscale.constraint_scaling_transform(condata, sf_xfer * sf_ell)
