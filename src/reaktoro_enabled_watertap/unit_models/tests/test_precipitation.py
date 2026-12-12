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
from reaktoro_enabled_watertap.unit_models.precipitation_unit import (
    PrecipitationUnit,
)
from reaktoro_enabled_watertap.utils.reaktoro_utils import (
    ViableReagents,
    ViablePrecipitants,
)

from reaktoro_enabled_watertap.unit_models.tests.test_multi_comp_feed_product import (
    build_case,
)
from reaktoro_pse.core.util_classes.cyipopt_solver import (
    get_cyipopt_watertap_solver,
)
from pyomo.environ import (
    assert_optimal_termination,
    value,
)
from idaes.core.util.model_statistics import degrees_of_freedom

import idaes.core.util.scaling as iscale
from pyomo.environ import (
    TransformationFactory,
    units as pyunits,
)
from watertap.costing import WaterTAPCosting

__author__ = "Alexander V. Dudchenko"


@pytest.mark.core
@pytest.mark.component
def test_precip_default():
    m = build_case("USDA_brackish", True)
    m.fs.precipitation = PrecipitationUnit(
        default_property_package=m.fs.properties,
    )
    m.fs.precipitation.fix_and_scale()

    m.fs.feed.outlet.connect_to(m.fs.precipitation.inlet)
    TransformationFactory("network.expand_arcs").apply_to(m)
    iscale.calculate_scaling_factors(m)

    m.fs.feed.initialize()
    m.fs.precipitation.initialize()
    m.fs.precipitation.report()

    assert degrees_of_freedom(m) == 0

    solver = get_cyipopt_watertap_solver()
    result = solver.solve(m, tee=True)
    assert_optimal_termination(result)
    m.fs.precipitation.report()
    assert degrees_of_freedom(m) == 0
    assert (
        pytest.approx(
            m.fs.precipitation.precipitation_reactor.flow_mass_precipitate[
                "Calcite"
            ].value,
            1e-5,
        )
        == 4.2934097847089723e-05
    )


@pytest.mark.core
@pytest.mark.component
def test_precip_no_reaktoro_default():
    m = build_case("USDA_brackish", True)
    m.fs.precipitation = PrecipitationUnit(
        default_property_package=m.fs.properties,
        add_reaktoro_chemistry=False,
    )
    m.fs.precipitation.fix_and_scale()

    m.fs.feed.outlet.connect_to(m.fs.precipitation.inlet)
    TransformationFactory("network.expand_arcs").apply_to(m)
    iscale.calculate_scaling_factors(m)

    m.fs.feed.initialize()
    m.fs.precipitation.initialize()
    m.fs.precipitation.report()

    assert degrees_of_freedom(m) == 0

    solver = get_cyipopt_watertap_solver()
    result = solver.solve(m, tee=True)
    assert_optimal_termination(result)
    m.fs.precipitation.report()
    assert degrees_of_freedom(m) == 0
    assert (
        pytest.approx(
            m.fs.precipitation.precipitation_reactor.flow_mass_precipitate[
                "Calcite"
            ].value,
            1e-3,
        )
        == 6.443e-08
    )


@pytest.mark.core
@pytest.mark.component
def test_costing():
    m = build_case("USDA_brackish", True)
    m.fs.costing = WaterTAPCosting()
    m.fs.precipitation = PrecipitationUnit(
        default_property_package=m.fs.properties,
        default_costing_package=m.fs.costing,
    )
    m.fs.precipitation.fix_and_scale()

    m.fs.feed.outlet.connect_to(m.fs.precipitation.inlet)
    m.fs.costing.cost_process()
    TransformationFactory("network.expand_arcs").apply_to(m)
    iscale.calculate_scaling_factors(m)
    m.fs.costing.initialize()
    m.fs.feed.initialize()
    m.fs.precipitation.initialize()
    m.fs.precipitation.report()

    assert degrees_of_freedom(m) == 0

    solver = get_cyipopt_watertap_solver()
    result = solver.solve(m, tee=True)
    assert_optimal_termination(result)
    m.fs.precipitation.report()
    assert degrees_of_freedom(m) == 0
    assert (
        pytest.approx(
            m.fs.precipitation.precipitation_reactor.costing.capital_cost.value,
            1e-1,
        )
        == 2433.2
    )
    assert (
        pytest.approx(
            m.fs.costing.aggregate_flow_costs["fs_precipitation_reagent_CaO"].value,
            1e-1,
        )
        == 48.914
    )

    assert (
        pytest.approx(
            m.fs.costing.aggregate_flow_costs["fs_precipitation_reagent_Na2CO3"].value,
            1e-1,
        )
        == 59.959
    )


@pytest.mark.core
@pytest.mark.component
def test_precipitation_with_all_options():
    m = build_case("USDA_brackish", True)
    m.fs.precipitation = PrecipitationUnit(
        default_property_package=m.fs.properties,
        selected_precipitants=ViablePrecipitants().keys(),
        selected_reagents=["CaO", "Na2CO3"],
    )
    m.fs.precipitation.fix_and_scale()

    m.fs.feed.outlet.connect_to(m.fs.precipitation.inlet)
    TransformationFactory("network.expand_arcs").apply_to(m)
    iscale.calculate_scaling_factors(m)

    m.fs.feed.initialize()
    m.fs.precipitation.initialize()
    m.fs.precipitation.report()

    assert degrees_of_freedom(m) == 0

    solver = get_cyipopt_watertap_solver()
    result = solver.solve(m, tee=True)
    assert_optimal_termination(result)
    m.fs.precipitation.report()
    assert degrees_of_freedom(m) == 0
    assert (
        pytest.approx(
            m.fs.precipitation.precipitation_reactor.flow_mass_precipitate[
                "Calcite"
            ].value,
            1e-5,
        )
        == 4.293409784706255e-05
    )
    assert (
        pytest.approx(
            m.fs.precipitation.precipitation_reactor.flow_mass_precipitate[
                "Gypsum"
            ].value,
            abs=1e-6,
        )
        == 0  # absent, sits at reaktoro-pse species_amount_zero_offset floor
    )
    assert (
        pytest.approx(
            m.fs.precipitation.precipitation_reactor.flow_mass_precipitate[
                "Brucite"
            ].value,
            abs=1e-6,
        )
        == 0  # absent, sits at reaktoro-pse species_amount_zero_offset floor
    )


@pytest.mark.core
@pytest.mark.component
def test_precipitation_with_custom_options():
    m = build_case("USDA_brackish", True)
    viable_precipitants = ViablePrecipitants()
    viable_precipitants.register_solid(
        "Anhydrite",
        172.17 * pyunits.g / pyunits.mol,
        {"Ca_2+": 1, "SO4_2-": 1},
        "Ca_2+",
    )
    viable_precipitants.register_solid(
        "Aragonite",
        100.09 * pyunits.g / pyunits.mol,
        {"Ca_2+": 1, "HCO3_-": 1},
        "Ca_2+",
    )
    viable_reagents = ViableReagents()
    viable_reagents.register_reagent(
        "NaOH",
        39.9971 * pyunits.g / pyunits.mol,
        {"Na_+": 1, "H2O": 1},
        solvent=("H2O", 18.01 * pyunits.g / pyunits.mol),
        purity=0.8,
    )
    m.fs.precipitation = PrecipitationUnit(
        default_property_package=m.fs.properties,
        selected_precipitants=["Anhydrite", "Aragonite"],
        viable_reagents=viable_reagents,
        viable_precipitants=viable_precipitants,
        selected_reagents=["NaOH"],
    )
    m.fs.precipitation.fix_and_scale()

    m.fs.feed.outlet.connect_to(m.fs.precipitation.inlet)
    TransformationFactory("network.expand_arcs").apply_to(m)
    iscale.calculate_scaling_factors(m)

    m.fs.feed.initialize()
    m.fs.precipitation.initialize()
    m.fs.precipitation.report()

    assert degrees_of_freedom(m) == 0

    solver = get_cyipopt_watertap_solver()
    result = solver.solve(m, tee=True)
    assert_optimal_termination(result)
    m.fs.precipitation.report()

    print(m.fs.precipitation.config.viable_reagents.solvents)

    mols_reagent = 0.8 / 39.9971
    mols_solvent = (1 - 0.8) / 18.01
    ratio = mols_solvent / mols_reagent
    assert degrees_of_freedom(m) == 0
    assert (
        pytest.approx(
            m.fs.precipitation.precipitation_reactor.flow_mol_solvent["H2O"].value,
            1e-5,
        )
        == 0.00011104941 * 2
    )
    assert (
        pytest.approx(
            m.fs.precipitation.precipitation_reactor.flow_mol_reagent["NaOH"].value,
            1e-5,
        )
        == 0.00020001450105132612 * 2
    )
    assert (
        pytest.approx(
            m.fs.precipitation.config.viable_reagents.solvents["NaOH"]["solvent_ratio"],
            1e-2,
        )
        == ratio
    )
    assert (
        pytest.approx(
            m.fs.precipitation.precipitation_reactor.flow_mol_solvent["H2O"].value
            / m.fs.precipitation.precipitation_reactor.flow_mol_reagent["NaOH"].value,
            1e-5,
        )
        == m.fs.precipitation.config.viable_reagents.solvents["NaOH"]["solvent_ratio"]
    )
    assert (
        pytest.approx(
            m.fs.precipitation.precipitation_reactor.flow_mass_precipitate[
                "Anhydrite"
            ].value,
            abs=1e-6,
        )
        == 0  # absent, sits at reaktoro-pse species_amount_zero_offset floor
    )
    assert (
        pytest.approx(
            m.fs.precipitation.precipitation_reactor.flow_mass_precipitate[
                "Aragonite"
            ].value,
            1e-5,
        )
        == 1.7143036e-05
    )


def build_case_with_dissolved_oxygen(feed_pressure):
    """Feed with Mn/Fe whose redox state is defined by dissolved oxygen"""
    from reaktoro_enabled_watertap.unit_models.multi_comp_feed_unit import (
        MultiCompFeed,
    )
    from reaktoro_enabled_watertap.water_sources.source_water_importer import (
        get_source_water_data,
    )
    from watertap.property_models.multicomp_aq_sol_prop_pack import (
        MCASParameterBlock,
        ActivityCoefficientModel,
        DensityCalculation,
    )
    from pyomo.environ import ConcreteModel
    from idaes.core import FlowsheetBlock

    mcas_props, feed_specs = get_source_water_data("sample_Mn_Fe_DO.yaml")
    mcas_props["activity_coefficient_model"] = ActivityCoefficientModel.ideal
    mcas_props["density_calculation"] = DensityCalculation.constant
    feed_specs["pressure"] = feed_pressure
    m = ConcreteModel()
    m.fs = FlowsheetBlock()
    m.fs.properties = MCASParameterBlock(**mcas_props)
    m.fs.feed = MultiCompFeed(
        default_property_package=m.fs.properties,
        reconcile_using_reaktoro=True,
        reaktoro_options=oxygen_reaktoro_options,
        **feed_specs,
    )
    m.fs.feed.fix_and_scale()
    return m


# pitzer.dat does not contain O2 or Mn/Fe solids
oxygen_reaktoro_options = {
    "database_file": "wateq4f.dat",
    "aqueous_phase": {"activity_model": "ActivityModelPhreeqc"},
}


@pytest.mark.core
@pytest.mark.component
@pytest.mark.parametrize("dissolve_oxygen", [False, True])
def test_precipitation_with_oxygen(dissolve_oxygen):
    from reaktoro_enabled_watertap.flowsheets.softening_oxidation.softening_oxidation import (
        get_viable_precipitants,
    )

    expected_pE = {False: 13.755, True: 14.034}
    m = build_case_with_dissolved_oxygen(2 * pyunits.atm)
    m.fs.precipitation = PrecipitationUnit(
        default_property_package=m.fs.properties,
        selected_precipitants=["Calcite", "Birnessite", "Fe(OH)3(a)"],
        viable_precipitants=get_viable_precipitants(),
        selected_reagents=["CaO"],
        track_pE=True,
        equilibrate_with_atmosphere=True,
        dissolve_oxygen_in_softening=dissolve_oxygen,
        reaktoro_options=oxygen_reaktoro_options,
    )
    m.fs.precipitation.fix_and_scale()
    reactor = m.fs.precipitation.precipitation_reactor
    assert reactor.dissolution_reactor.pressure_balance[0].active == False
    if dissolve_oxygen:
        assert reactor.O2_fugacity.fixed
        assert pytest.approx(reactor.O2_fugacity.value, 1e-5) == 0.21
        assert (
            m.fs.precipitation.precipitation_block.config.system_state_modifier[
                "O2_fugacity"
            ]
            is reactor.O2_fugacity
        )
    else:
        assert reactor.find_component("O2_fugacity") is None

    m.fs.feed.outlet.connect_to(m.fs.precipitation.inlet)
    TransformationFactory("network.expand_arcs").apply_to(m)
    iscale.calculate_scaling_factors(m)

    m.fs.feed.initialize()
    m.fs.precipitation.initialize()
    assert degrees_of_freedom(m) == 0

    solver = get_cyipopt_watertap_solver()
    result = solver.solve(m, tee=True)
    assert_optimal_termination(result)
    m.fs.precipitation.report()
    assert degrees_of_freedom(m) == 0

    # pressure equality is broken, outlet and waste are at atmospheric pressure
    assert pytest.approx(reactor.inlet.pressure[0].value, 1e-5) == 2 * 101325
    assert pytest.approx(reactor.outlet.pressure[0].value, 1e-5) == 101325
    assert pytest.approx(reactor.waste.pressure[0].value, 1e-5) == 101325

    # Feed DO is sufficient to oxidize all Mn and Fe, opening softening to air
    # raises DO to saturation, which raises pE
    assert (
        pytest.approx(reactor.pE["outlet"].value, 1e-3) == expected_pE[dissolve_oxygen]
    )
    assert pytest.approx(reactor.pH["outlet"].value, 1e-3) == 7.0249
    assert (
        pytest.approx(reactor.flow_mol_precipitate["Birnessite"].value, 1e-3)
        == 1.8202e-05
    )
    assert (
        pytest.approx(reactor.flow_mol_precipitate["Fe(OH)3(a)"].value, 1e-3)
        == 1.7885e-05
    )


def build_oxygen_dosing_case(**oxygen_kwargs):
    from reaktoro_enabled_watertap.flowsheets.softening_oxidation.softening_oxidation import (
        get_viable_precipitants,
    )

    m = build_case_with_dissolved_oxygen(1 * pyunits.atm)
    m.fs.precipitation = PrecipitationUnit(
        default_property_package=m.fs.properties,
        selected_precipitants=["Calcite", "Birnessite", "Fe(OH)3(a)"],
        viable_precipitants=get_viable_precipitants(),
        selected_reagents=["CaO"],
        track_pE=True,
        equilibrate_with_atmosphere=True,
        reaktoro_options=oxygen_reaktoro_options,
        **oxygen_kwargs,
    )
    return m


@pytest.mark.core
@pytest.mark.component
@pytest.mark.parametrize(
    "oxygen_kwargs, expected",
    [
        ({"oxygen_dose": 5}, {"dose": 5, "pE": 13.9815}),
        (
            {"dissolved_oxygen_target": 8 * pyunits.mg / pyunits.L},
            {"dose": 7.2908, "pE": 14.0181, "DO": 8},
        ),
    ],
)
def test_precipitation_with_oxygen_dosing(oxygen_kwargs, expected):
    m = build_oxygen_dosing_case(**oxygen_kwargs)
    m.fs.precipitation.fix_and_scale()
    unit = m.fs.precipitation
    reactor = unit.precipitation_reactor
    # O2 is added only as reaktoro chemistry modifier
    assert (
        unit.precipitation_block.config.chemistry_modifier["O2_dose"]
        is unit.flow_mol_O2_added
    )
    if "DO" in expected:
        assert unit.dissolved_oxygen_target.fixed
        assert unit.oxygen_dose.fixed == False
        assert (
            unit.precipitation_block.config.outputs[("speciesAmount", "O2")]
            is unit.flow_mol_dissolved_O2_out
        )
    else:
        assert unit.oxygen_dose.fixed
        assert unit.find_component("dissolved_oxygen_target") is None

    m.fs.feed.outlet.connect_to(unit.inlet)
    TransformationFactory("network.expand_arcs").apply_to(m)
    iscale.calculate_scaling_factors(m)
    m.fs.feed.initialize()
    unit.initialize()
    assert degrees_of_freedom(m) == 0

    solver = get_cyipopt_watertap_solver()
    result = solver.solve(m, tee=True)
    assert_optimal_termination(result)
    unit.report()
    assert degrees_of_freedom(m) == 0

    assert pytest.approx(unit.oxygen_dose.value, 1e-3) == expected["dose"]
    assert pytest.approx(reactor.pE["outlet"].value, 1e-3) == expected["pE"]
    # 1 mg/L at 1 L/s
    assert pytest.approx(unit.flow_mol_O2_added.value, 1e-3) == (
        expected["dose"] * 1e-3 / 31.998
    )
    if "DO" in expected:
        assert pytest.approx(value(unit.dissolved_oxygen_out), 1e-5) == expected["DO"]
        # feed DO (1 mg/L) + dose - DO out is O2 consumed oxidizing Mn_2+ to
        # Birnessite (Fe is already Fe(III) in feed speciation), ~0.29 mg/L for 1 mg/L Mn
        consumed = 1 + unit.oxygen_dose.value - expected["DO"]
        assert pytest.approx(consumed, 1e-2) == 0.5 * 31.998 / 54.938
    assert (
        pytest.approx(reactor.flow_mol_precipitate["Birnessite"].value, 1e-3)
        == 1.8202e-05
    )
    assert (
        pytest.approx(reactor.flow_mol_precipitate["Fe(OH)3(a)"].value, 1e-3)
        == 1.7885e-05
    )


@pytest.mark.core
@pytest.mark.component
@pytest.mark.parametrize(
    "oxygen_kwargs",
    [
        {"oxygen_dose": 5, "dissolved_oxygen_target": 8},
        {"oxygen_dose": 5, "dissolve_oxygen_in_softening": True},
        {"dissolved_oxygen_target": 8, "dissolve_oxygen_in_softening": True},
    ],
)
def test_precipitation_oxygen_options_exclusive(oxygen_kwargs):
    with pytest.raises(ValueError, match="Provide only one of oxygen_dose"):
        build_oxygen_dosing_case(**oxygen_kwargs)
