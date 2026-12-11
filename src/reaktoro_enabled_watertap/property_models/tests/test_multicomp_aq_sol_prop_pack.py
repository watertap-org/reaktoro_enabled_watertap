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
"""Checks seawater options in extended MCAS against WaterTAP seawater property
package for NaCl solution with same TDS"""

import pytest
from pyomo.environ import (
    ConcreteModel,
    Var,
    assert_optimal_termination,
    value,
)
from idaes.core import FlowsheetBlock
import idaes.core.util.scaling as iscale
from watertap.core.solvers import get_solver
from watertap.property_models.seawater_prop_pack import SeawaterParameterBlock

from reaktoro_enabled_watertap.property_models.multicomp_aq_sol_prop_pack import (
    MCASParameterBlock,
    OsmoticPressureCalculation,
    ViscosityCalculation,
    DensityCalculation,
    MaterialFlowBasis,
)

__author__ = "Alexander V. Dudchenko"

MW = {"Na_+": 22.99e-3, "Cl_-": 35.45e-3}


def build(basis, seawater=True):
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.sw = SeawaterParameterBlock()
    options = {}
    if seawater:
        options = dict(
            density_calculation=DensityCalculation.seawater,
            osmotic_pressure_calculation=OsmoticPressureCalculation.seawater,
            viscosity_calculation=ViscosityCalculation.seawater,
        )
    m.fs.mc = MCASParameterBlock(
        solute_list=["Na_+", "Cl_-"],
        mw_data=MW,
        charge={"Na_+": 1, "Cl_-": -1},
        material_flow_basis=basis,
        **options,
    )
    m.fs.sw_state = m.fs.sw.build_state_block([0])
    m.fs.mc_state = m.fs.mc.build_state_block([0])
    return m


def fix_state(m, T, tds):
    a = m.fs.sw_state[0]
    b = m.fs.mc_state[0]
    for s in (a, b):
        s.temperature.fix(T)
        s.pressure.fix(101325)
    a.flow_mass_phase_comp["Liq", "H2O"].fix(1 - tds)
    a.flow_mass_phase_comp["Liq", "TDS"].fix(tds)
    mass = {"H2O": 1 - tds, "Na_+": tds * MW["Na_+"] / sum(MW.values())}
    mass["Cl_-"] = tds - mass["Na_+"]
    if b.params.config.material_flow_basis == MaterialFlowBasis.mass:
        for j, v in mass.items():
            b.flow_mass_phase_comp["Liq", j].fix(v)
    else:
        mw = dict(MW, H2O=value(b.params.mw_comp["H2O"]))
        for j, v in mass.items():
            b.flow_mol_phase_comp["Liq", j].fix(v / mw[j])
    return a, b


@pytest.mark.core
@pytest.mark.unit
def test_default_matches_watertap_mcas():
    m = build(MaterialFlowBasis.mass, seawater=False)
    b = m.fs.mc_state[0]
    assert not isinstance(b.visc_d_phase, Var)
    b.pressure_osm_phase
    assert not hasattr(b, "osm_coeff")
    assert not hasattr(m.fs.mc, "osm_coeff_param_1")


@pytest.mark.core
@pytest.mark.component
@pytest.mark.parametrize("basis", [MaterialFlowBasis.mass, MaterialFlowBasis.molar])
@pytest.mark.parametrize("T, tds", [(298.15, 0.035), (318.15, 0.07), (298.15, 0.002)])
def test_seawater_options_match_seawater_prop_pack(basis, T, tds):
    m = build(basis)
    a, b = fix_state(m, T, tds)
    for s in (a, b):
        s.pressure_osm_phase
        s.visc_d_phase
        s.dens_mass_phase
    m.fs.mc.set_default_scaling("flow_mol_phase_comp", 1, index=("Liq", "H2O"))
    iscale.calculate_scaling_factors(m)
    assert iscale.get_scaling_factor(b.pressure_osm_phase["Liq"]) is not None
    assert iscale.get_scaling_factor(b.osm_coeff) == 1
    assert iscale.get_scaling_factor(b.visc_d_phase["Liq"]) == 1e3
    result = get_solver().solve(m)
    assert_optimal_termination(result)
    for prop in ["pressure_osm_phase", "visc_d_phase", "dens_mass_phase"]:
        assert value(getattr(b, prop)["Liq"]) == pytest.approx(
            value(getattr(a, prop)["Liq"]), rel=1e-4
        )
    assert value(b.osm_coeff) == pytest.approx(value(a.osm_coeff), rel=1e-4)
