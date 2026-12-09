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

from reaktoro_enabled_watertap.flowsheets.softening_oxidation import (
    softening_oxidation as so,
)
from idaes.core.util.model_statistics import degrees_of_freedom
import pytest

__author__ = "Alexander V. Dudchenko"


@pytest.mark.flowsheets
def test_softening_oxidation_pH_sweep():
    """Softening open to air, pE is set by O2 saturation and drops ~1 unit per pH unit"""
    expected = {
        8.5: {"pE": 12.559, "CaO": 194.80, "Fe": 99.923},
        9.5: {"pE": 11.559, "CaO": 202.07, "Fe": 99.775},
        10.5: {"pE": 10.559, "CaO": 392.62, "Fe": 98.274},
    }
    m = so.build_model(
        "sample_Mn_Fe_DO.yaml",
        dissolve_oxygen_in_softening=True,
        equilibrate_with_atmosphere=True,
    )
    so.initialize(m)
    assert degrees_of_freedom(m) == 0
    results = so.sweep_softening_pH(m, list(expected.keys()))
    so.display_sweep_results(results, "open to air")
    for pH, data in expected.items():
        assert pytest.approx(results[pH]["softened pH"], 1e-5) == pH
        assert pytest.approx(results[pH]["feed pE"], 1e-3) == 13.747
        assert pytest.approx(results[pH]["softened pE"], 1e-3) == data["pE"]
        assert pytest.approx(results[pH]["CaO dose (mg/L)"], 1e-3) == data["CaO"]
        assert pytest.approx(results[pH]["Mn_2+ removed (%)"], 1e-3) == 100
        assert pytest.approx(results[pH]["Fe_2+ removed (%)"], 1e-3) == data["Fe"]


@pytest.mark.flowsheets
def test_softening_oxidation_DO_target_pH_sweep():
    """O2 dose is solved for to reach target DO at softening outlet, pE is set by
    target DO and drops ~1 unit per pH unit, O2 dose is independent of pH"""
    expected = {
        8.5: {"pE": 12.4676, "CaO": 194.80, "Fe": 99.923},
        9.5: {"pE": 11.4675, "CaO": 202.07, "Fe": 99.775},
        10.5: {"pE": 10.4676, "CaO": 392.62, "Fe": 98.274},
    }
    m = so.build_model(
        "sample_Mn_Fe_DO.yaml",
        dissolve_oxygen_in_softening=False,
        equilibrate_with_atmosphere=True,
        dissolved_oxygen_target=4,
    )
    so.initialize(m)
    assert degrees_of_freedom(m) == 0
    results = so.sweep_softening_pH(m, list(expected.keys()))
    so.display_sweep_results(results, "DO target 4 mg/L")
    for pH, data in expected.items():
        assert pytest.approx(results[pH]["softened pH"], 1e-5) == pH
        assert pytest.approx(results[pH]["feed pE"], 1e-3) == 13.747
        assert pytest.approx(results[pH]["DO out (mg/L)"], 1e-5) == 4
        # 4 mg/L target - 1 mg/L feed DO + ~0.29 mg/L to oxidize 1 mg/L Mn
        assert pytest.approx(results[pH]["O2 dose (mg/L)"], 1e-3) == 3.2895
        assert pytest.approx(results[pH]["softened pE"], 1e-3) == data["pE"]
        assert pytest.approx(results[pH]["CaO dose (mg/L)"], 1e-3) == data["CaO"]
        assert pytest.approx(results[pH]["Mn_2+ removed (%)"], 1e-3) == 100
        assert pytest.approx(results[pH]["Fe_2+ removed (%)"], 1e-3) == data["Fe"]
