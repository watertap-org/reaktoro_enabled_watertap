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
from reaktoro_enabled_watertap.unit_models.multi_comp_pump_unit import (
    MultiCompPumpUnit,
)
from reaktoro_enabled_watertap.unit_models.multi_comp_ro_unit import (
    MultiCompROUnit,
    get_ion_elements,
)
from reaktoro_enabled_watertap.unit_models.tests.test_multi_comp_feed_product import (
    build_case,
)
from reaktoro_pse.core.util_classes.cyipopt_solver import (
    get_cyipopt_watertap_solver,
)
from pyomo.environ import (
    assert_optimal_termination,
    TransformationFactory,
    value,
    units as pyunits,
)
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.core.util.exceptions import ConfigurationError
import idaes.core.util.scaling as iscale

from watertap.costing import WaterTAPCosting

__author__ = "Alexander V. Dudchenko"

LMH = pyunits.L / pyunits.m**2 / pyunits.hr
# fixed RO inlet pressure, so results do not depend on osmotic pressure based pump
# pressure guess (same as pressure in prior TDS based RO model test)
RO_PRESSURE = 19.17 * pyunits.bar


def build_and_solve(external_pump=True, costing=False, **ro_kwargs):
    m = build_case("USDA_brackish", True, seawater_properties=True)
    if costing:
        m.fs.costing = WaterTAPCosting()
        ro_kwargs["default_costing_package"] = m.fs.costing
    if external_pump:
        m.fs.pump_unit = MultiCompPumpUnit(
            default_property_package=m.fs.properties,
            initialization_pressure=RO_PRESSURE,
        )
    elif ro_kwargs.get("add_feed_pump"):
        ro_kwargs["pump_options"] = {"initialization_pressure": RO_PRESSURE}
    m.fs.ro_unit = MultiCompROUnit(
        default_property_package=m.fs.properties, **ro_kwargs
    )
    if external_pump:
        m.fs.feed.outlet.connect_to(m.fs.pump_unit.inlet)
        m.fs.pump_unit.outlet.connect_to(m.fs.ro_unit.feed)
    else:
        m.fs.feed.outlet.connect_to(m.fs.ro_unit.feed)
    TransformationFactory("network.expand_arcs").apply_to(m)
    if external_pump:
        m.fs.pump_unit.fix_and_scale()
    m.fs.ro_unit.fix_and_scale()
    assert degrees_of_freedom(m) == 0
    iscale.calculate_scaling_factors(m)

    m.fs.feed.initialize()
    if external_pump:
        m.fs.pump_unit.initialize()
    m.fs.ro_unit.initialize()
    m.fs.ro_unit.report()
    assert degrees_of_freedom(m) == 0

    solver = get_cyipopt_watertap_solver()
    result = solver.solve(m, tee=True)
    assert_optimal_termination(result)
    m.fs.ro_unit.report()
    assert degrees_of_freedom(m) == 0
    return m


def flux_lmh(m):
    return value(
        pyunits.convert(
            m.fs.ro_unit.ro_unit.flux_mass_phase_comp_avg[0, "Liq", "H2O"],
            to_units=pyunits.kg / (pyunits.m**2 * pyunits.hr),
        )
    )


def pressure_bar(m):
    return value(
        pyunits.convert(m.fs.ro_unit.ro_unit.inlet.pressure[0], to_units=pyunits.bar)
    )


def check_charge_neutrality(m):
    """permeate and interface are neutral at every node"""
    ro = m.fs.ro_unit.ro_unit
    pp = ro.config.property_package
    for x in ro.difference_elements:
        for res in [
            ro.eq_electroneutrality_permeate_node[0, x],
            ro.eq_electroneutrality_interface_node[0, x],
        ]:
            assert abs(value(res.body)) < 1e-8


@pytest.mark.core
@pytest.mark.unit
def test_get_ion_elements():
    assert get_ion_elements("Na_+") == {"Na": 1}
    assert get_ion_elements("SO4_2-") == {"S": 1, "O": 4}
    assert get_ion_elements("HCO3_-") == {"H": 1, "C": 1, "O": 3}
    assert get_ion_elements("H4SiO4") == {"H": 4, "Si": 1, "O": 4}
    with pytest.raises(ValueError):
        get_ion_elements("Fe(OH)_2+")


@pytest.mark.core
@pytest.mark.unit
def test_build_options():
    m = build_case("USDA_brackish", False)
    m.fs.ro_unit = MultiCompROUnit(
        default_property_package=m.fs.properties,
        B_comp={"Ca_2+": 0.01 * LMH, "SO4_2-": 1e-9},
        add_reaktoro_chemistry=False,
    )
    ro = m.fs.ro_unit.ro_unit
    assert ro._balance_ions == ["Cl_-"]
    assert not ro.eq_electroneutrality_permeate.active
    assert not hasattr(m.fs.ro_unit, "ro_feed")  # no translators
    m.fs.ro_unit.set_fixed_operation()
    assert value(ro.B_comp[0, "Ca_2+"]) == pytest.approx(0.01 / 3.6e6)
    assert value(ro.B_comp[0, "SO4_2-"]) == pytest.approx(1e-9)
    assert value(ro.B_comp[0, "Na_+"]) == pytest.approx(0.126 / 3.6e6)
    assert ro.B_comp[0, "Na_+"].fixed

    with pytest.raises(ValueError):
        m.fs.ro_unit_bad = MultiCompROUnit(
            default_property_package=m.fs.properties,
            B_comp={"Li_+": 1e-8},
            add_reaktoro_chemistry=False,
        )


@pytest.mark.core
@pytest.mark.unit
def test_charge_balance_ion_required():
    from watertap.property_models.multicomp_aq_sol_prop_pack import (
        MCASParameterBlock,
    )
    from pyomo.environ import ConcreteModel
    from idaes.core import FlowsheetBlock

    m = ConcreteModel()
    m.fs = FlowsheetBlock()
    m.fs.properties = MCASParameterBlock(
        solute_list=["Na_+", "SO4_2-"],
        mw_data={"H2O": 18e-3, "Na_+": 23e-3, "SO4_2-": 96e-3},
        charge={"Na_+": 1, "SO4_2-": -2},
        diffusivity_data={("Liq", "Na_+"): 1.33e-9, ("Liq", "SO4_2-"): 1.07e-9},
        material_flow_basis="molar",
    )
    with pytest.raises(ConfigurationError):
        m.fs.ro_unit = MultiCompROUnit(
            default_property_package=m.fs.properties, add_reaktoro_chemistry=False
        )


@pytest.mark.core
@pytest.mark.component
def test_default_options():
    m = build_and_solve()
    check_charge_neutrality(m)
    assert m.fs.ro_unit.config.interface_speciation == "water_removal"
    assert pytest.approx(flux_lmh(m), 1e-2) == FLUX_OSMOTIC
    assert pytest.approx(pressure_bar(m), 1e-2) == PRESSURE_OSMOTIC
    ro = m.fs.ro_unit.ro_unit
    assert pytest.approx(value(ro.scaling_tendency["Calcite"]), 1e-2) == CALCITE_OSMOTIC
    assert pytest.approx(value(ro.scaling_tendency["Gypsum"]), 1e-2) == GYPSUM_OSMOTIC
    assert (
        pytest.approx(value(m.fs.ro_unit.ro_interface_pH), 1e-2) == INTERFACE_PH_OSMOTIC
    )
    assert value(m.fs.ro_unit.tds_rejection) > 0.98
    # seawater osmotic pressure correlation is used at interface
    sb = ro.feed_side.properties_interface[0, ro.length_domain.last()]
    assert sb.eq_osm_coeff.active
    assert 0.8 < value(sb.osm_coeff) < 1


@pytest.mark.core
@pytest.mark.component
def test_constant_pH():
    m = build_and_solve(interface_speciation="constant_pH")
    check_charge_neutrality(m)
    assert pytest.approx(flux_lmh(m), 1e-2) == FLUX_OSMOTIC
    ro = m.fs.ro_unit.ro_unit
    assert (
        pytest.approx(value(ro.scaling_tendency["Calcite"]), 1e-2)
        == CALCITE_CONSTANT_PH
    )
    assert (
        pytest.approx(value(ro.scaling_tendency["Gypsum"]), 1e-2) == GYPSUM_CONSTANT_PH
    )
    # no pH change across feed channel
    assert value(m.fs.ro_unit.ro_interface_pH) == pytest.approx(
        value(m.fs.ro_unit.feed_pH), rel=1e-6
    )
    assert value(m.fs.ro_unit.product_pH) == pytest.approx(
        value(m.fs.ro_unit.feed_pH), rel=1e-6
    )


@pytest.mark.core
@pytest.mark.component
def test_with_integrated_pump_and_erd():
    m = build_and_solve(external_pump=False, add_feed_pump=True, add_erd=True)
    check_charge_neutrality(m)
    assert pytest.approx(flux_lmh(m), 1e-2) == FLUX_PUMP_ERD
    assert pytest.approx(pressure_bar(m), 1e-2) == PRESSURE_PUMP_ERD
    ro = m.fs.ro_unit.ro_unit
    assert (
        pytest.approx(value(ro.scaling_tendency["Calcite"]), 1e-2) == CALCITE_PUMP_ERD
    )
    assert pytest.approx(value(ro.scaling_tendency["Gypsum"]), 1e-2) == GYPSUM_PUMP_ERD


@pytest.mark.core
@pytest.mark.component
def test_user_options():
    m = build_and_solve(
        selected_scalants={"Brucite": 1, "Calcite": 1},
        build_monotonic_cp_constraint=False,
        ro_options_dict={"finite_elements": 5},
        charge_balance={"cation": "Na_+", "anion": "Cl_-", "ratio": 1},
        B_comp={"Ca_2+": 0.05 * LMH, "Mg_2+": 0.05 * LMH, "SO4_2-": 0.03 * LMH},
    )
    check_charge_neutrality(m)
    ro = m.fs.ro_unit.ro_unit
    # we have 5 finite elements + 1 for 0th node
    assert len(ro.length_domain) == 6
    # pair shares charge correction
    for x in ro.difference_elements:
        assert value(ro.charge_flux_correction[0, x, "Na_+"]) == pytest.approx(
            value(ro.charge_flux_correction[0, x, "Cl_-"]), rel=1e-5
        )
    # lower B for divalent ions gives higher rejection
    assert value(ro.rejection_phase_comp[0, "Liq", "SO4_2-"]) > value(
        ro.rejection_phase_comp[0, "Liq", "Na_+"]
    )
    assert pytest.approx(flux_lmh(m), 1e-2) == FLUX_USER
    assert pytest.approx(value(ro.scaling_tendency["Calcite"]), 1e-2) == CALCITE_USER
    assert pytest.approx(value(ro.scaling_tendency["Brucite"]), 1e-2) == BRUCITE_USER


@pytest.mark.core
@pytest.mark.component
def test_water_removal_with_bulk_pH():
    m = build_and_solve(use_bulkcomp_for_effluent_pH=True)
    check_charge_neutrality(m)
    ro = m.fs.ro_unit.ro_unit
    assert pytest.approx(flux_lmh(m), 1e-2) == FLUX_OSMOTIC
    assert pytest.approx(value(ro.scaling_tendency["Calcite"]), 1e-2) == CALCITE_OSMOTIC
    assert pytest.approx(value(ro.scaling_tendency["Gypsum"]), 1e-2) == GYPSUM_OSMOTIC
    assert (
        pytest.approx(value(m.fs.ro_unit.ro_interface_pH), 1e-2) == INTERFACE_PH_OSMOTIC
    )
    assert pytest.approx(value(m.fs.ro_unit.retentate_pH), 1e-2) == RETENTATE_PH_BULK
    # bulk water removed equals permeate water (mass balance), interface removes more
    permeate_water = value(ro.mixed_permeate[0].flow_mol_phase_comp["Liq", "H2O"])
    assert value(ro.bulk_water_removed) == pytest.approx(permeate_water, rel=1e-6)
    assert value(ro.interface_water_removed) > permeate_water


@pytest.mark.core
@pytest.mark.unit
def test_invalid_speciation_options():
    m = build_case("USDA_brackish", False)
    with pytest.raises(ConfigurationError):
        m.fs.ro_unit = MultiCompROUnit(
            default_property_package=m.fs.properties, interface_speciation="other"
        )
    with pytest.raises(ConfigurationError):
        m.fs.ro_unit_bulk = MultiCompROUnit(
            default_property_package=m.fs.properties,
            interface_speciation="constant_pH",
            use_bulkcomp_for_effluent_pH=True,
        )


@pytest.mark.core
@pytest.mark.component
def test_costing():
    m = build_and_solve(costing=True)
    ro = m.fs.ro_unit.ro_unit
    assert pytest.approx(flux_lmh(m), 1e-2) == FLUX_OSMOTIC
    assert pytest.approx(value(ro.costing.capital_cost), 1e-2) == CAPEX
    assert pytest.approx(value(ro.costing.fixed_operating_cost), 1e-2) == OPEX


@pytest.mark.core
@pytest.mark.component
def test_without_reaktoro():
    m = build_and_solve(add_reaktoro_chemistry=False)
    check_charge_neutrality(m)
    assert pytest.approx(flux_lmh(m), 1e-2) == FLUX_OSMOTIC
    # retentate pH equals feed pH without reaktoro
    assert value(m.fs.ro_unit.retentate_pH) == pytest.approx(
        value(m.fs.ro_unit.feed_pH)
    )


# expected values (seawater density, osmotic pressure and viscosity, fixed pressure)
FLUX_OSMOTIC = 15.018
PRESSURE_OSMOTIC = 19.17
CALCITE_OSMOTIC = 4.9122
GYPSUM_OSMOTIC = 0.94906
INTERFACE_PH_OSMOTIC = 7.0304
RETENTATE_PH_BULK = 7.0344
CALCITE_CONSTANT_PH = 5.6066
GYPSUM_CONSTANT_PH = 0.97695
FLUX_PUMP_ERD = 15.018
PRESSURE_PUMP_ERD = 19.17
CALCITE_PUMP_ERD = 4.9122
GYPSUM_PUMP_ERD = 0.94906
# NOTE: with 5 finite elements RO initialization converges to higher recovery
# (~79%, inlet velocity ~0.05 m/s) than with default 10 elements (~61%)
FLUX_USER = 15.014
CALCITE_USER = 12.774
BRUCITE_USER = 1.4462e-06
CAPEX = 8745.6
OPEX = 874.56
