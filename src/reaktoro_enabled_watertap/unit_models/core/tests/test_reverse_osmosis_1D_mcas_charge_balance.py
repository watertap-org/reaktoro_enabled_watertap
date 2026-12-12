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

import pytest
from pyomo.environ import (
    ConcreteModel,
    assert_optimal_termination,
    value,
)
from pyomo.util.check_units import assert_units_consistent
from idaes.core import FlowsheetBlock
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.core.util.exceptions import ConfigurationError
import idaes.core.util.scaling as iscale
from watertap.core.solvers import get_solver
from watertap.property_models.multicomp_aq_sol_prop_pack import MCASParameterBlock
from watertap.unit_models.reverse_osmosis_1D import (
    ConcentrationPolarizationType,
    MassTransferCoefficient,
    PressureChangeType,
)

from reaktoro_enabled_watertap.unit_models.core.reverse_osmosis_1D_mcas import (
    ReverseOsmosis1DMCAS,
)

__author__ = "Alexander V. Dudchenko"

# seawater like feed, mol per kg water (Cl adjusted for neutral feed)
MW = {
    "H2O": 18.015e-3,
    "Na_+": 22.99e-3,
    "Ca_2+": 40.078e-3,
    "Mg_2+": 24.305e-3,
    "Cl_-": 35.45e-3,
    "SO4_2-": 96.06e-3,
    "HCO3_-": 61.017e-3,
}
CHARGE = {
    "Na_+": 1,
    "Ca_2+": 2,
    "Mg_2+": 2,
    "Cl_-": -1,
    "SO4_2-": -2,
    "HCO3_-": -1,
}
DIFFUS = {
    "Na_+": 1.33e-9,
    "Ca_2+": 0.792e-9,
    "Mg_2+": 0.706e-9,
    "Cl_-": 2.03e-9,
    "SO4_2-": 1.06e-9,
    "HCO3_-": 1.185e-9,
}
B = {
    "Na_+": 3.5e-8,
    "Ca_2+": 1e-9,
    "Mg_2+": 1e-9,
    "Cl_-": 3.5e-8,
    "SO4_2-": 5e-10,
    "HCO3_-": 2e-8,
}
MOLALITY = {
    "Na_+": 0.469,
    "Ca_2+": 0.0103,
    "Mg_2+": 0.0528,
    "SO4_2-": 0.0282,
    "HCO3_-": 0.0024,
}
MOLALITY["Cl_-"] = sum(CHARGE[j] * m for j, m in MOLALITY.items())
WATER_FLOW = 1 / 3.6  # kg/s
FLOW_MOL = {j: WATER_FLOW * m for j, m in MOLALITY.items()}
FLOW_MOL["H2O"] = WATER_FLOW / MW["H2O"]

SINGLE = {"ion": "Cl_-"}
PAIR = {"cation": "Na_+", "anion": "Cl_-", "ratio": 1.0}


def build_ro(charge_balance, material_flow_basis="molar", scale=True):
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = MCASParameterBlock(
        solute_list=list(CHARGE.keys()),
        diffusivity_data={("Liq", j): d for j, d in DIFFUS.items()},
        mw_data=MW,
        charge=CHARGE,
        material_flow_basis=material_flow_basis,
    )
    m.fs.unit = ReverseOsmosis1DMCAS(
        property_package=m.fs.props,
        has_pressure_change=True,
        concentration_polarization_type=ConcentrationPolarizationType.calculated,
        mass_transfer_coefficient=MassTransferCoefficient.calculated,
        pressure_change_type=PressureChangeType.calculated,
        transformation_scheme="BACKWARD",
        transformation_method="dae.finite_difference",
        finite_elements=10,
        charge_balance=charge_balance,
    )
    unit = m.fs.unit
    for j, flow in FLOW_MOL.items():
        if material_flow_basis == "molar":
            unit.inlet.flow_mol_phase_comp[0, "Liq", j].fix(flow)
            m.fs.props.set_default_scaling(
                "flow_mol_phase_comp", 1 / flow, index=("Liq", j)
            )
        else:
            unit.inlet.flow_mass_phase_comp[0, "Liq", j].fix(flow * MW[j])
            m.fs.props.set_default_scaling(
                "flow_mass_phase_comp", 1 / (flow * MW[j]), index=("Liq", j)
            )
    unit.inlet.pressure[0].fix(70e5)
    unit.inlet.temperature[0].fix(273.15 + 25)
    unit.area.fix(20)
    unit.length.fix(8)
    unit.A_comp.fix(4.2e-12)
    for j, b in B.items():
        unit.B_comp[0, j].fix(b)
    unit.permeate.pressure[0].fix(101325)
    unit.feed_side.channel_height.fix(0.001)
    unit.feed_side.spacer_porosity.fix(0.97)
    if scale:
        iscale.calculate_scaling_factors(m)
    return m


def solve_ro(m):
    assert degrees_of_freedom(m) == 0
    m.fs.unit.initialize()
    result = get_solver().solve(m)
    assert_optimal_termination(result)
    return m


def charge_residuals(unit):
    """relative charge imbalance of permeate flux and interface at each node"""
    pp = unit.config.property_package
    perm, interface = [], []
    for x in unit.difference_elements:
        flux = {
            j: value(unit.flux_mass_phase_comp[0, x, "Liq", j] / pp.mw_comp[j])
            for j in CHARGE
        }
        conc = {
            j: value(
                unit.feed_side.properties_interface[0, x].conc_mass_phase_comp["Liq", j]
                / pp.mw_comp[j]
            )
            for j in CHARGE
        }
        for vals, res in ((flux, perm), (conc, interface)):
            res.append(
                abs(sum(CHARGE[j] * v for j, v in vals.items()))
                / sum(abs(CHARGE[j]) * v for j, v in vals.items())
            )
    return perm, interface


def mixed_permeate_residual(unit):
    flows = {
        j: value(unit.mixed_permeate[0].flow_mol_phase_comp["Liq", j]) for j in CHARGE
    }
    return abs(sum(CHARGE[j] * f for j, f in flows.items())) / sum(
        abs(CHARGE[j]) * f for j, f in flows.items()
    )


@pytest.mark.core
@pytest.mark.unit
@pytest.mark.parametrize("charge_balance", [SINGLE, PAIR], ids=["single", "pair"])
@pytest.mark.parametrize("basis", ["molar", "mass"])
def test_build(charge_balance, basis):
    m = build_ro(charge_balance, basis)
    unit = m.fs.unit
    assert_units_consistent(unit)
    assert degrees_of_freedom(m) == 0
    assert not unit.eq_electroneutrality_permeate.active
    for x in unit.difference_elements:
        assert not unit.eq_flux_mass[0, x, "Liq", "Cl_-"].active
        assert not unit.eq_concentration_polarization[0, x, "Cl_-"].active
        assert unit.eq_concentration_polarization[0, x, "Na_+"].active
        if charge_balance is PAIR:
            assert not unit.eq_flux_mass[0, x, "Liq", "Na_+"].active
        else:
            assert unit.eq_flux_mass[0, x, "Liq", "Na_+"].active
    assert len(unit.eq_electroneutrality_permeate_node) == 10
    assert len(unit.eq_electroneutrality_interface_node) == 10
    assert hasattr(unit, "eq_charge_balance_split") == (charge_balance is PAIR)


@pytest.mark.core
@pytest.mark.unit
@pytest.mark.parametrize(
    "charge_balance, error",
    [
        ({"ion": "K_+"}, ValueError),
        ({"cation": "Cl_-", "anion": "Na_+"}, ValueError),
        ({"cation": "Na_+", "anion": "Cl_-", "ratio": 0}, ValueError),
        ({"cation": "Na_+", "anion": "Cl_-", "ratio": -1}, ValueError),
        ({"ion": "Cl_-", "anion": "Cl_-"}, ValueError),
    ],
)
def test_invalid_charge_balance(charge_balance, error):
    with pytest.raises(error):
        build_ro(charge_balance, scale=False)


@pytest.mark.core
@pytest.mark.component
@pytest.mark.parametrize("charge_balance", [SINGLE, PAIR], ids=["single", "pair"])
@pytest.mark.parametrize("basis", ["molar", "mass"])
def test_solve_neutral_at_each_node(charge_balance, basis):
    m = solve_ro(build_ro(charge_balance, basis))
    unit = m.fs.unit
    perm, interface = charge_residuals(unit)
    assert max(perm) < 1e-8
    assert max(interface) < 1e-8
    # mixed permeate is neutral as a consequence
    assert mixed_permeate_residual(unit) < 1e-8
    B_cl = [value(unit.B_balance[0, x, "Cl_-"]) for x in unit.difference_elements]
    assert min(B_cl) > 0
    # B of balancing ion varies along module
    assert max(B_cl) / min(B_cl) > 1.001
    if charge_balance is PAIR:
        # ratio 1: cation and anion carry equal share of charge correction
        for x in unit.difference_elements:
            q_na = value(unit.charge_flux_correction[0, x, "Na_+"])
            q_cl = value(unit.charge_flux_correction[0, x, "Cl_-"])
            assert q_na == pytest.approx(q_cl, rel=1e-6)
            assert abs(q_na) > 0
    assert value(unit.recovery_vol_phase[0, "Liq"]) > 0.05
    assert value(unit.rejection_phase_comp[0, "Liq", "Na_+"]) > 0.9


@pytest.mark.core
@pytest.mark.component
def test_molar_matches_mass_with_charge_balance():
    results = {}
    for basis in ["molar", "mass"]:
        unit = solve_ro(build_ro(SINGLE, basis)).fs.unit
        results[basis] = [
            value(unit.recovery_vol_phase[0, "Liq"]),
            *[value(unit.rejection_phase_comp[0, "Liq", j]) for j in CHARGE],
            *[value(v) for v in unit.B_balance.values()],
        ]
    assert results["molar"] == pytest.approx(results["mass"], rel=1e-6)


@pytest.mark.core
@pytest.mark.component
def _B_deviation(unit, ion):
    """max relative deviation of per node B from B_comp"""
    return max(
        abs(value(unit.B_balance[0, x, ion] / unit.B_comp[0, ion]) - 1)
        for x in unit.difference_elements
    )


@pytest.mark.core
@pytest.mark.component
def test_pair_ratio():
    """pair shares the charge correction, so B of each ion moves less from its
    B_comp than the single balancing ion has to"""
    unit_single = solve_ro(build_ro(SINGLE)).fs.unit
    dev_single_cl = _B_deviation(unit_single, "Cl_-")

    m = solve_ro(build_ro(PAIR))
    unit = m.fs.unit
    dev_na_1 = _B_deviation(unit, "Na_+")
    dev_cl_1 = _B_deviation(unit, "Cl_-")
    assert dev_single_cl > 0
    assert dev_na_1 < dev_single_cl
    assert dev_cl_1 < dev_single_cl

    unit.charge_balance_ratio.fix(3)
    result = get_solver().solve(m)
    assert_optimal_termination(result)
    for x in unit.difference_elements:
        q_na = value(unit.charge_flux_correction[0, x, "Na_+"])
        q_cl = value(unit.charge_flux_correction[0, x, "Cl_-"])
        assert q_na == pytest.approx(3 * q_cl, rel=1e-6)
    # larger cation share moves Na B more and Cl B less
    assert _B_deviation(unit, "Na_+") > dev_na_1
    assert _B_deviation(unit, "Cl_-") < dev_cl_1
    perm, interface = charge_residuals(unit)
    assert max(perm) < 1e-8
    assert max(interface) < 1e-8


@pytest.mark.core
@pytest.mark.unit
def test_skk_not_supported():
    from watertap.unit_models.reverse_osmosis_base import TransportModel

    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = MCASParameterBlock(
        solute_list=list(CHARGE.keys()),
        diffusivity_data={("Liq", j): d for j, d in DIFFUS.items()},
        mw_data=MW,
        charge=CHARGE,
        material_flow_basis="molar",
    )
    with pytest.raises(ConfigurationError):
        m.fs.unit = ReverseOsmosis1DMCAS(
            property_package=m.fs.props,
            transport_model=TransportModel.SKK,
            charge_balance=SINGLE,
        )
