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

"""Softening of groundwater with dissolved Mn and Fe, with dissolved oxygen (DO) tracking.

Feed redox state is defined by measured DO, and pE is reconciled from it by Reaktoro.
The pE is then passed into the softening unit, where O2 can be supplied to oxidize and
remove Mn (as Birnessite) and Fe (as Fe(OH)3(a)) by either:
    - opening softening to air (dissolve_oxygen_in_softening, fixed O2 fugacity of 0.21 bar)
    - dosing O2 to reach a target dissolved O2 at the outlet (dissolved_oxygen_target),
      the required O2 dose is solved for

Flowsheet: feed -> softening -> product
"""

from reaktoro_enabled_watertap.unit_models.multi_comp_feed_unit import (
    MultiCompFeed,
)
from reaktoro_enabled_watertap.water_sources.source_water_importer import (
    get_source_water_data,
)
from reaktoro_enabled_watertap.unit_models.multi_comp_product_unit import (
    MultiCompProduct,
)
from reaktoro_enabled_watertap.unit_models.precipitation_unit import (
    PrecipitationUnit,
)
from reaktoro_enabled_watertap.utils.reaktoro_utils import ViablePrecipitants
from pyomo.environ import (
    ConcreteModel,
    TransformationFactory,
    assert_optimal_termination,
    value,
    units as pyunits,
)
from watertap.property_models.multicomp_aq_sol_prop_pack import (
    MCASParameterBlock,
    ActivityCoefficientModel,
    DensityCalculation,
)
from idaes.core import FlowsheetBlock
from idaes.core.util.model_statistics import degrees_of_freedom
import idaes.core.util.scaling as iscale
from reaktoro_pse.core.util_classes.cyipopt_solver import (
    get_cyipopt_watertap_solver,
)

__author__ = "Alexander V. Dudchenko"

# pitzer.dat does not contain O2 or Mn/Fe solids, so we use wateq4f.dat
REAKTORO_OPTIONS = {
    "database_file": "wateq4f.dat",
    "aqueous_phase": {"activity_model": "ActivityModelPhreeqc"},
}


def main(pH_values=[8.5, 9.5, 10.5], dissolved_oxygen_target=4):
    results = {}
    cases = {
        "sealed": {"dissolve_oxygen_in_softening": False},
        "open to air": {"dissolve_oxygen_in_softening": True},
        f"DO target {dissolved_oxygen_target} mg/L": {
            "dissolve_oxygen_in_softening": False,
            "dissolved_oxygen_target": dissolved_oxygen_target,
        },
    }
    for case, kwargs in cases.items():
        m = build_model(**kwargs)
        initialize(m)
        results[case] = sweep_softening_pH(m, pH_values)
        display_sweep_results(results[case], case)
    return results


def get_viable_precipitants():
    """Default precipitants with Mn and Fe solids formed through oxidation"""
    viable_precipitants = ViablePrecipitants()
    # Mn_2+ + 0.5 O2 + H2O -> MnO2 + 2H+
    viable_precipitants.register_solid(
        "Birnessite",
        86.937 * pyunits.g / pyunits.mol,
        {"Mn_2+": 1, "H2O": 1},
        "Mn_2+",
        reaktoro_modifier={"Mn": -1, "O": -2},
    )
    # Fe_2+ + 0.25 O2 + 2.5 H2O -> Fe(OH)3 + 2H+
    viable_precipitants.register_solid(
        "Fe(OH)3(a)",
        106.867 * pyunits.g / pyunits.mol,
        {"Fe_2+": 1, "H2O": 2.5},
        "Fe_2+",
        reaktoro_modifier={"Fe": -1, "O": -3, "H": -3},
    )
    return viable_precipitants


def build_model(
    water_case="sample_Mn_Fe_DO.yaml",
    dissolve_oxygen_in_softening=True,
    equilibrate_with_atmosphere=True,
    softening_reagents=["CaO"],
    selected_precipitants=["Calcite", "Brucite", "Birnessite", "Fe(OH)3(a)"],
    dissolved_oxygen_target=None,
):
    """Builds feed -> softening -> product flowsheet

    Args:
        water_case (str): water source yaml file, should provide dissolved oxygen
        dissolve_oxygen_in_softening (bool): if True, softening is equilibrated with O2 in air
        equilibrate_with_atmosphere (bool): if True, softening outlet pressure is fixed to atmospheric
        softening_reagents (list): reagents used in softening
        selected_precipitants (list): solids that can form in softening
        dissolved_oxygen_target (float or pyomo quantity): target dissolved O2 (mg/L) at softening outlet,
            O2 dose to reach it is solved for, can not be used with dissolve_oxygen_in_softening
    """
    mcas_props, feed_specs = get_source_water_data(water_case)
    mcas_props["activity_coefficient_model"] = ActivityCoefficientModel.ideal
    mcas_props["density_calculation"] = DensityCalculation.constant

    m = ConcreteModel()
    m.water_case = water_case
    m.fs = FlowsheetBlock()
    m.fs.properties = MCASParameterBlock(**mcas_props)
    m.fs.feed = MultiCompFeed(
        default_property_package=m.fs.properties,
        reconcile_using_reaktoro=True,
        reaktoro_options=REAKTORO_OPTIONS,
        **feed_specs,
    )
    m.fs.softening_unit = PrecipitationUnit(
        default_property_package=m.fs.properties,
        selected_precipitants=selected_precipitants,
        viable_precipitants=get_viable_precipitants(),
        selected_reagents=softening_reagents,
        add_alkalinity=True,
        track_pE=True,
        equilibrate_with_atmosphere=equilibrate_with_atmosphere,
        dissolve_oxygen_in_softening=dissolve_oxygen_in_softening,
        dissolved_oxygen_target=dissolved_oxygen_target,
        reaktoro_options=REAKTORO_OPTIONS,
    )
    m.fs.product = MultiCompProduct(
        default_property_package=m.fs.properties,
        track_pE=True,
    )
    m.flowsheet_unit_order = [m.fs.feed, m.fs.softening_unit, m.fs.product]

    m.fs.feed.outlet.connect_to(m.fs.softening_unit.inlet)
    m.fs.softening_unit.outlet.connect_to(m.fs.product.inlet)
    TransformationFactory("network.expand_arcs").apply_to(m)

    for unit in m.flowsheet_unit_order:
        unit.fix_and_scale()
    iscale.calculate_scaling_factors(m)
    assert degrees_of_freedom(m) == 0
    return m


def initialize(m, tee=False):
    for unit in m.flowsheet_unit_order:
        unit.initialize()
    solve_model(m, tee=tee)


def set_softening_pH(m, pH):
    """solve for reagent dose that reaches target softening pH,
    only valid with single softening reagent"""
    m.fs.softening_unit.set_optimization_operation()
    m.fs.softening_unit.precipitation_reactor.pH["outlet"].fix(pH)
    assert degrees_of_freedom(m) == 0


def solve_model(m, tee=False):
    solver = get_cyipopt_watertap_solver()
    result = solver.solve(m, tee=tee)
    assert_optimal_termination(result)
    return result


def get_results(m):
    unit = m.fs.softening_unit
    reactor = unit.precipitation_reactor
    feed = m.fs.feed.feed
    results = {
        "softened pH": value(reactor.pH["outlet"]),
        "feed pE": value(feed.pE),
        "softened pE": value(reactor.pE["outlet"]),
    }
    for reagent in reactor.reagent_dose:
        results[f"{reagent} dose (mg/L)"] = value(
            pyunits.convert(reactor.reagent_dose[reagent], pyunits.mg / pyunits.L)
        )
    if unit.find_component("oxygen_dose") is not None:
        results["O2 dose (mg/L)"] = value(unit.oxygen_dose)
    if unit.find_component("dissolved_oxygen_out") is not None:
        results["DO out (mg/L)"] = value(unit.dissolved_oxygen_out)
    for precipitant, ion in [("Birnessite", "Mn_2+"), ("Fe(OH)3(a)", "Fe_2+")]:
        if precipitant in reactor.flow_mol_precipitate:
            results[f"{ion} removed (%)"] = (
                value(
                    reactor.flow_mol_precipitate[precipitant]
                    / feed.properties[0].flow_mol_phase_comp["Liq", ion]
                )
                * 100
            )
    return results


def sweep_softening_pH(m, pH_values, tee=False):
    """sweeps softening pH, and tracks how pE (and Mn/Fe removal) change"""
    results = {}
    for pH in pH_values:
        set_softening_pH(m, pH)
        solve_model(m, tee=tee)
        results[pH] = get_results(m)
    return results


def display_sweep_results(results, case):
    print(f"---- softening {case} ----")
    for pH, data in results.items():
        print(", ".join(f"{key}: {val:.4g}" for key, val in data.items()))


if __name__ == "__main__":
    main()
