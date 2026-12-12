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
    units as pyunits,
)
from pyomo.util.check_units import assert_units_consistent
from idaes.core import FlowsheetBlock
from idaes.core.util.model_statistics import degrees_of_freedom
import idaes.core.util.scaling as iscale
from watertap.core.solvers import get_solver
from watertap.property_models.multicomp_aq_sol_prop_pack import MCASParameterBlock
from watertap.unit_models.reverse_osmosis_1D import (
    ReverseOsmosis1D,
    ConcentrationPolarizationType,
    MassTransferCoefficient,
    PressureChangeType,
)

from reaktoro_enabled_watertap.unit_models.core.reverse_osmosis_1D_mcas import (
    ReverseOsmosis1DMCAS,
)

__author__ = "Alexander V. Dudchenko"

# NaCl feed, 35 g/L-ish seawater, same as WaterTAP MCAS RO test
MW = {"H2O": 18.015e-3, "Na_+": 22.99e-3, "Cl_-": 35.45e-3}
FEED_FLOW_MASS = 1 / 3.6  # kg/s
FEED_MASS_FRAC_NACL = 0.03
FLOW_MASS = {
    "Na_+": FEED_FLOW_MASS * FEED_MASS_FRAC_NACL * MW["Na_+"] / (58.44e-3),
    "Cl_-": FEED_FLOW_MASS * FEED_MASS_FRAC_NACL * MW["Cl_-"] / (58.44e-3),
    "H2O": FEED_FLOW_MASS * (1 - FEED_MASS_FRAC_NACL),
}


def build_ro(material_flow_basis, ro_class=ReverseOsmosis1DMCAS, scale=True):
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = MCASParameterBlock(
        solute_list=["Na_+", "Cl_-"],
        diffusivity_data={("Liq", "Na_+"): 1.33e-9, ("Liq", "Cl_-"): 2.03e-9},
        mw_data={"H2O": MW["H2O"], "Na_+": MW["Na_+"], "Cl_-": MW["Cl_-"]},
        charge={"Na_+": 1, "Cl_-": -1},
        material_flow_basis=material_flow_basis,
    )
    m.fs.unit = ro_class(
        property_package=m.fs.props,
        has_pressure_change=True,
        concentration_polarization_type=ConcentrationPolarizationType.calculated,
        mass_transfer_coefficient=MassTransferCoefficient.calculated,
        pressure_change_type=PressureChangeType.calculated,
        transformation_scheme="BACKWARD",
        transformation_method="dae.finite_difference",
        finite_elements=10,
    )
    unit = m.fs.unit
    for j, flow in FLOW_MASS.items():
        if material_flow_basis == "molar":
            unit.inlet.flow_mol_phase_comp[0, "Liq", j].fix(flow / MW[j])
            m.fs.props.set_default_scaling(
                "flow_mol_phase_comp", 1 / (flow / MW[j]), index=("Liq", j)
            )
        else:
            unit.inlet.flow_mass_phase_comp[0, "Liq", j].fix(flow)
            m.fs.props.set_default_scaling(
                "flow_mass_phase_comp", 1 / flow, index=("Liq", j)
            )
    unit.inlet.pressure[0].fix(70e5)
    unit.inlet.temperature[0].fix(273.15 + 25)
    unit.area.fix(37)
    unit.length.fix(16)
    unit.A_comp.fix(4.2e-12)
    # Cl_- B is set by WaterTAP mixed permeate electroneutrality constraint
    unit.B_comp[0, "Na_+"].fix(3.5e-8)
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
    unit = m.fs.unit
    return {
        "recovery": value(unit.recovery_vol_phase[0, "Liq"]),
        "flux_H2O": value(unit.flux_mass_phase_comp_avg[0, "Liq", "H2O"]),
        "rejection_Na": value(unit.rejection_phase_comp[0, "Liq", "Na_+"]),
        "rejection_Cl": value(unit.rejection_phase_comp[0, "Liq", "Cl_-"]),
        "B_Cl": value(unit.B_comp[0, "Cl_-"]),
        "deltaP": value(unit.deltaP[0]),
        "permeate_Na": value(
            unit.mixed_permeate[0].flow_mass_phase_comp["Liq", "Na_+"]
        ),
        "permeate_H2O": value(
            unit.mixed_permeate[0].flow_mass_phase_comp["Liq", "H2O"]
        ),
    }


@pytest.mark.core
@pytest.mark.unit
@pytest.mark.parametrize("basis", ["molar", "mass"])
def test_units_consistent(basis):
    m = build_ro(basis)
    assert_units_consistent(m.fs.unit)


@pytest.mark.core
@pytest.mark.unit
def test_watertap_ro_fails_with_molar_basis():
    """guard: if WaterTAP fixes molar basis support, we can drop our override"""
    from pyomo.core.base.units_container import InconsistentUnitsError

    with pytest.raises(InconsistentUnitsError):
        m = build_ro("molar", ro_class=ReverseOsmosis1D, scale=False)
        assert_units_consistent(m.fs.unit)


@pytest.mark.core
@pytest.mark.component
def test_molar_matches_mass_basis():
    """same RO on molar and mass basis MCAS must give same solution, and
    mass basis must match WaterTAP ReverseOsmosis1D"""
    results_molar = solve_ro(build_ro("molar"))
    results_mass = solve_ro(build_ro("mass"))
    results_watertap = solve_ro(build_ro("mass", ro_class=ReverseOsmosis1D))
    for key, val in results_watertap.items():
        assert pytest.approx(results_mass[key], rel=1e-6) == val
        assert pytest.approx(results_molar[key], rel=1e-6) == val
    # sanity check on solution
    assert results_molar["recovery"] > 0.05
    assert results_molar["rejection_Na"] > 0.9
