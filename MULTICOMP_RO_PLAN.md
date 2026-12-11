# Plan: multi-component RO without translators

Branch: `update_to_multicomp_ro`

## Goal

Replace the translator-based RO in `MultiCompROUnit` (MCAS -> single-solute seawater/NaCl
package -> MCAS) with an RO model that runs directly on the flowsheet's MCAS property package:

- each ion has its own B value and its own concentration polarization
- charge neutrality is enforced at every node with a naive rule on a user-chosen balancing ion
- no `Translator` blocks are left in the RO path

We keep our own minimal RO model in this repo. It subclasses WaterTAP's `ReverseOsmosis1D` and
overrides only the methods that need fixing, and does not depend on upstream changes. WaterTAP
can port it later if they want it.

## Background

- WaterTAP 1.7.0 (installed) already has PR #1836 "Make RO compatible with MCAS":
  - per-ion `B_comp`
  - per-ion concentration polarization (each ion's `diffus_phase_comp`)
  - one `eq_electroneutrality_permeate` on the **mixed** permeate
- **Molar-basis blocker:** WaterTAP RO only works with mass-basis property packages, and this repo's
  MCAS is molar (`flow_mol_phase_comp`). Checked with `assert_units_consistent` on
  `ReverseOsmosis1D`:
  - mass basis: OK
  - molar basis: `InconsistentUnitsError`, because `mass_transfer_phase_comp` (kg/m/s) +
    `feed_side.mass_transfer_term` (mol/m/s)
  - WaterTAP main (1.9.0.dev0) is the same.
- WaterTAP's `StoichiometricReactor` already handles both bases (see
  `watertap/unit_models/stoichiometric_reactor.py`, ~lines 560-665): it branches on
  `property_package.config.material_flow_basis` and converts with `mw_comp[j]` for molar. We
  use the same pattern.
- A single electroneutrality constraint on the mixed permeate allows charge imbalance at
  individual points along the module. Neutrality has to hold at every node.

## Design decisions

1. **Own RO model** in `src/reaktoro_enabled_watertap/unit_models/core/reverse_osmosis_1D_mcas.py`
   (name TBD). It subclasses `watertap.unit_models.reverse_osmosis_1D.ReverseOsmosis1DData` and
   overrides only:
   - **mass transfer terms** (RO1D `_add_mass_transfer`: `eq_mass_transfer_term`,
     `eq_connect_mass_transfer`, `eq_mass_flux_equal_mass_transfer`, `eq_permeate_production`):
     basis-aware. For molar basis, `mass_transfer_term = mass term / mw_comp[j]`, and permeate
     material flow terms are compared on the matching basis.
   - **electroneutrality**, enforced at every node rather than on the mixed permeate:
     - **Membrane-water interface (required):** for each node x,
       Σ zⱼ · c_int,j / MWⱼ = 0. This replaces the balancing ion's concentration polarization
       equation (`eq_concentration_polarization[t, x, ion_bal]`). Without it, per-ion
       polarization with different diffusivities leaves the interface charged at random points.
     - **Permeate flux:** for each node x, Σ zⱼ · flux_mass_j / MWⱼ = 0. With different B values
       per ion, a neutral interface does not give a neutral permeate, so this is needed as well.
       - The balancing ion(s) get a **unique, free B at each node**, `B_balance[t, x, ion]`.
         The flux equation keeps WaterTAP's form (`eq_flux_mass`), but for a balancing ion it
         uses `B_balance[t, x, ion]` in place of the fixed `B_comp[t, ion]`. Each node adds one
         free B and one neutrality constraint, so DOF is unchanged.
       - The model structure stays close to WaterTAP's (no flux equations are removed), and the
         B profile along the module is reportable.
       - `B_comp[t, ion]` for balancing ions is not used in the flux equations. It stays fixed
         and serves as the initial guess for `B_balance`.
     - **Charge balancing modes** (config `charge_balance`):
       - **Single ion**, e.g. `{"ion": "Cl_-"}`: one balancing ion, with its own free
         `B_balance[t, x]` per node.
       - **Cation/anion pair with a ratio**, e.g.
         `{"cation": "Na_+", "anion": "Cl_-", "ratio": 1.0}`: both ions get a free
         `B_balance` per node, tied by `B_balance[t, x, cation] = ratio · B_balance[t, x, anion]`.
         Each node then has two free B values, one neutrality constraint and one ratio
         constraint, so DOF is unchanged. The ratio is a fixed Var, so it can be swept or
         optimized.
       - Alternative definition to confirm in M2: the ratio could instead split the charge
         correction between the two ions. The B-ratio form is the default because it keeps
         both B values positive and physically interpretable.
     - The same pattern applies at the interface if replacing the balancing ion's polarization
       equation proves hard to initialize: give the balancing ion(s) a free per-node mass
       transfer coefficient, `K_balance[t, x, ion]`, instead of removing the equation.
     - WaterTAP's `eq_electroneutrality_permeate` (mixed permeate) is redundant and gets
       deactivated, or not built.
   - Any scaling or initialization hooks those changes touch.
   - Everything else is inherited.
2. **Reaktoro at the interface** (superseded in M3, see `interface_speciation` modes): keep the feed speciation (feed pH/pE and composition). Map it to
   the final-node interface composition with **per-ion element chemistry modifiers** at the feed's
   water amount (not one `H2O_evaporation` modifier, which assumes all ions concentrate
   together). The interface is neutral by construction (decision 1), so the modifiers need no
   charge correction of their own. Use the same approach for the bulk/retentate pH block.
   - Fallback if this proves fragile: today's TDS-ratio water removal.
3. **MVC is out of scope for now.** It keeps its translators and `utils/translator_utils.py`,
   because the WaterTAP evaporator and compressor need seawater properties for enthalpy. All
   translator code is removed from the RO path. MVC is a separate follow-up.

## Milestones

### M1: basis-aware MCAS RO model (standalone)

- Create the RO1D subclass with basis-aware mass-transfer overrides (decision 1, first bullet).
- Tests (unit, no Reaktoro):
  - `assert_units_consistent` passes for molar and mass MCAS.
  - Na/Cl with molar MCAS solves and matches the mass-basis MCAS solution: same inputs,
    tight tolerance on flux, recovery and rejection.
- **Done when:** molar and mass give the same answer.
- **Status: done.** Code in `unit_models/core/reverse_osmosis_1D_mcas.py`
  (`ReverseOsmosis1DMCAS` and `MCASMembraneChannel1DBlock`); tests in
  `unit_models/core/tests/test_reverse_osmosis_1D_mcas.py`.
  - Molar, mass, and WaterTAP `ReverseOsmosis1D` (mass) agree to 1e-6.
  - Molar basis needed fixes beyond the mass-transfer terms:
    - state-arg helpers (channel `_get_state_args` and `_get_state_args_interface`, RO
      `_get_state_args_permeate`) hard-code `flow_mass_phase_comp`. We rename the key in and
      out instead of copying WaterTAP's code.
    - RO scaling rescales permeate `flow_mass_phase_comp`, which molar MCAS builds on demand.
      We build it at construction, and deactivate its mass-to-mol link at the unused
      first-element permeate state so DOF stays 0.
    - scaling of `mass_transfer_phase_comp`, `eq_mass_transfer_term` and
      `eq_mass_flux_equal_mass_transfer` uses mass-based factors (material factor / mw).
  - A guard test fails if WaterTAP's own RO starts supporting molar basis, so we know when
    the override can go.

### M2: per-node electroneutrality

- Add a `charge_balance` config with two modes: a single ion, or a cation/anion pair plus a
  ratio. Validate:
  - the ions are in `ion_set`
  - in the pair, the cation is positive and the anion is negative
  - the ratio is > 0
  - otherwise raise ValueError
- Add `B_balance[t, x, ion]` (free, lb 0, initialized from `B_comp`) for the balancing ion(s),
  and override `eq_flux_mass` so balancing ions use it.
  - Add the per-node permeate-flux neutrality constraint.
  - In pair mode, add the per-node constraint `B_balance[cation] = ratio · B_balance[anion]`.
- Add the per-node interface neutrality constraint, replacing the balancing ion's polarization
  equation. If that is hard to initialize, use a free `K_balance` instead (see decision 1).
- Deactivate the mixed-permeate constraint.
- Scale the new vars and constraints:
  - `B_balance` like `B_comp`
  - neutrality constraints by the charge-weighted mol scale of the ions
- Tests:
  - multi-ion case (Na, Cl, Ca, Mg, SO4, HCO3), molar MCAS, both modes: DOF 0, optimal solve
  - |Σ z·c| at the interface and |Σ z·flux| at every node are below tolerance
  - the mixed permeate is neutral as a consequence
  - `B_balance` varies along the module and stays positive
  - pair mode: the ratio holds at every node; changing the ratio shifts the B values as expected
  - an invalid balancing ion or ratio raises an error
- **Done when:** the multi-ion case solves in both modes with neutrality at every node.
- **Status: done.** Code in `ReverseOsmosis1DMCAS` (config `charge_balance`, default None =
  WaterTAP mixed-permeate behavior); tests in
  `unit_models/core/tests/test_reverse_osmosis_1D_mcas_charge_balance.py` (molar and mass,
  single and pair).
  - New components: `B_balance[t, x, ion]`, `eq_flux_mass_balance`,
    `eq_electroneutrality_permeate_node`, `eq_electroneutrality_interface_node` (replaces
    the CP equation of the single ion, or of the anion in pair mode), and for pair mode
    `charge_balance_ratio`, `charge_flux_correction`, `eq_charge_balance_split`. SD transport
    only (SKK raises ConfigurationError).
  - Interface neutrality replacing the CP equation initializes fine; `K_balance` was not needed.
    `initialize_build` pre-solves with WaterTAP structure (B_balance fixed at B_comp, CP for all
    ions, neutrality off), then re-solves with neutrality on and the inlet fixed.
  - WaterTAP's solute flux lb (1e-8 kg/m2/s) and recovery lb (1e-5) are NaCl-specific and make
    minor ions (SO4, Ca, Mg, HCO3 with low B) infeasible; relaxed to 0 for solutes.
  - Seawater case (B_Na 0.126 LMH): single-ion mode gives B_Cl 0.106-0.108 LMH along the module.
  - **Pair mode = shared charge correction** (the B-ratio form was dropped: it ignored the pair's
    B_comp and its magnitude was set by minor ions). Each pair ion starts at its B_comp, its per
    node charge correction is
    q_j = z_j·(B_balance_j − B_comp_j)·(c_int,j − c_perm,j)/MW_j (Expression
    `charge_flux_correction`), and `eq_charge_balance_split` sets q_cat = ratio·q_an
    (`charge_balance_ratio`, fixed Var). Ratio 1 splits the imbalance evenly, so neither ion is
    driven to high transport.
    - Seawater case, B_comp 0.126 LMH for both: single mode B_Cl 0.106-0.108 (−15%); pair
      ratio 1 B_Na 0.136-0.138 (+9%), B_Cl 0.116-0.117 (−8%).

### M3: rewrite `MultiCompROUnit` on the new model

- **Config:**
  - Remove `ro_property_package`. RO, pump and ERD all use `default_property_package`.
  - `B_comp`: dict mapping ion to a value with units. Unlisted ions default to the current TDS
    value, 0.126 LMH (`0.126 / (3600 * 1000)` m/s).
  - `charge_balance`, passed through to the RO model.
    - Single-ion mode, e.g. `{"ion": "Cl_-"}`. Default: Cl⁻ if present, else the most
      concentrated ion with the opposite charge to the dominant cation.
    - Pair mode, e.g. `{"cation": "Na_+", "anion": "Cl_-", "ratio": 1.0}`.
  - `minimum_tds_rejection` (default 0.98). It replaces the TDS rejection bound in
    `set_optimization_operation`.
- **Build:**
  - The new RO model connects directly: feed -> (pump) -> RO -> (ERD) -> retentate, and
    RO -> product.
  - The pH/pE vars move to unit-level vars (`feed_pH`, `retentate_pH`, ...). Ports are
    registered on the pump, RO and ERD ports.
  - TDS expressions (sum of solutes) for feed, interface, retentate and permeate, plus TDS
    rejection. These replace every `ro_solute_type` use: monotone CP (on interface TDS),
    rejection bound, report.
  - **Remove:**
    - the three `Translator` blocks
    - `setup_inlet_translator_block` and `setup_outlet_translator_block`
    - `get_ro_solute_type`
    - translator scaling and `init_translator_block` calls
    - the `ro_property_package` default-scaling code
- **Reaktoro:** per-ion modifiers (decision 2) for the scaling block and the bulk pH block. Drop
  `water_removed_at_interface`, `water_removed_in_feed` and their constraints, unless we use
  the fallback.
- **set_fixed_operation:** fix A and the per-ion B values (from config); module defaults
  unchanged.
- **Scaling:** per-ion `B_comp`, TDS rejection, neutrality constraints.
- **Initialize:** propagate the feed to the pump or RO, run `init_ro_unit`, propagate to the ERD
  and product, then initialize the Reaktoro blocks. No translator steps.
- **Report:** per-ion concentrations and rejections for feed, retentate and permeate; TDS;
  balancing-ion B profile (inlet, outlet, min, max); pair ratio; interface pH; scaling
  tendencies.
- Tests: rewrite `unit_models/tests/test_multi_comp_ro.py`:
  - build, initialize, solve with and without pump/ERD
  - `B_comp` override is applied
  - with Reaktoro: scaling tendencies and interface pH are reported
  - sanity check: with equal B for every ion, water flux and TDS rejection are within a few
    percent of the old TDS-model results
- **Done when:** the RO unit tests pass and nothing in the RO path imports `Translator`.
- **Status: done** (flowsheets still use the old API until M4).
  - Unit-level pH/pE vars renamed: `feed_pH`, `retentate_pH`, `product_pH`, `ro_interface_pH`
    (and `*_pE`); constraints `eq_retentate_pH`, `eq_product_pH`. TDS: `feed_tds`,
    `retentate_tds`, `product_tds`, `interface_tds[x]`, `tds_rejection`,
    `eq_minimum_tds_rejection` (Param `minimum_tds_rejection`, active after
    `set_optimization_operation`). Default `charge_balance` is `{"ion": "Cl_-"}`, otherwise
    ConfigurationError. `B_comp` values are pyomo quantities or floats in m/s.
  - **Interface speciation (replaces decision 2).** Our models track speciation as apparent
    species (elemental basis) + pH. RO gives the true elemental interface composition but no
    model of how true species (e.g. CO2) change, so config `interface_speciation` has two modes:
    - `constant_pH`: no pH change across the feed channel. Reaktoro uses the apparent
      interface composition at feed pH/pE, no modifiers, no speciation block
      (`assert_charge_neutrality=False`). `ro_interface_pH == feed_pH`.
      `use_bulkcomp_for_effluent_pH` is not allowed in this mode.
    - `water_removal` (default): the Reaktoro input composition is feed solute flows minus
      mixed permeate solute flows, at feed water (`reaktoro_feed_flow_mol_phase_comp`).
      It is speciated at feed pH and RO inlet pressure. A single `H2O_evaporation` modifier
      then removes water so interface TDS (mass) / water matches (`interface_water_removed`).
      Reproduces the prior TDS approach with per-ion transport. For the bulk pH block the
      water removed equals the permeate water (mass balance).
  - **Charge neutrality at solver iterates**: permeate is neutral only at the converged
    solution. The retained composition goes through the speciation block, which absorbs any
    imbalance with its charge neutrality ion. Water removal is neutral, so the property block
    sees no imbalance. (Replaced per-ion `X_permeated` modifiers paired with the balancing
    ion, which added one Reaktoro input per ion.)
  - Brackish test (USDA, equal B 0.126 LMH): flux 15.02 LMH and pressure 19.17 bar match the
    old TDS model (15.018 / 19.171), TDS rejection 0.982. Calcite / gypsum SI: constant_pH
    7.58 / 1.21, water_removal 6.37 / 1.17 (interface pH 7.01), old TDS model 4.98 / 0.96.
  - **Seawater properties for MCAS** (`property_models/multicomp_aq_sol_prop_pack.py`):
    drop-in `MCASParameterBlock` subclass adding `osmotic_pressure_calculation`
    (`ideal`/`seawater`) and `viscosity_calculation` (`constant`/`seawater`). The seawater
    options use the Sharqawy/Nayar correlations from WaterTAP's seawater package on total
    solute mass fraction (TDS mw 31.4 g/mol), plus the existing `DensityCalculation.seawater`.
    Defaults are the same as WaterTAP MCAS. They match `SeawaterParameterBlock` for NaCl at
    the same TDS, on mass and molar basis. Caveat: the correlation assumes sea salt
    composition. For sulfate/bicarbonate rich brackish water it gives about 15% higher osmotic
    pressure than van't Hoff, because the real particle count per gram TDS is lower.
  - RO tests now use seawater density, osmotic pressure and viscosity: flux 15.02 LMH,
    pressure 19.79 bar, water_removal calcite / gypsum 6.08 / 1.13 (interface pH 7.02),
    constant_pH 7.20 / 1.16.

### M4: flowsheets and clean-up

- Update `flowsheets/softening_acid_ro/softening_acid_ro.py` and
  `flowsheets/ro_init_benchmark/ro_init_benchmark.py`: drop `SeawaterParameterBlock` from the
  RO path, and pass `B_comp` and `charge_balance` where needed.
- Rebaseline their tests. Expected shifts:
  - switch flowsheets to our `MCASParameterBlock` with seawater osmotic pressure, viscosity
    and density, which keeps hydraulics close to the old seawater RO
  - diffusivity is per ion
- Remove translator-related tests for RO. Keep `translator_utils.py` for MVC only.
- Bump `pyproject.toml` `watertap>=` to the version we build against. We need #1836 (1.7.0+);
  decide whether to go to 1.8+/main for #1896 (Sherwood number and friction factor by module
  type), which also shifts results.
- **Done when:** the full test suite passes against the pinned WaterTAP.
- **Status: mostly done, HPRO open.**
  - Both flowsheets use our `MCASParameterBlock` with seawater density, osmotic pressure and
    viscosity. There is no RO property package, and the flowsheets bound `feed_pH` instead of
    `ro_feed.pH`. `pyproject.toml` pins `watertap>=1.7.0`.
  - RO unit tests run at a fixed 19.17 bar inlet pressure, so results do not depend on the
    pump's osmotic pressure guess. The integrated pump now honors
    `pump_options.initialization_pressure`. With 5 finite elements, RO initialization finds a
    higher-recovery solution (79%, inlet velocity 0.05 m/s).
  - `softening_acid_ro`: the 8 non-HPRO cases are rebaselined, LCOW within 3% of the
    translator model (brackish +0.3 to +1.3%, seawater -2 to -2.6%). The seawater HPRO cases
    stall at 78-80% recovery. They are feasible (primal infeasibility 1e-10) but the dual
    infeasibility stays at about 5e-7 against `tol=1e-8`, likely because the inexact Reaktoro
    Hessian has more inputs (permeated-ion modifiers). With `tol=1e-6`, 80% solves:
    LCOW 0.985 vs 1.047 old, Na2CO3 0.255 vs 0.288.
  - `ro_init_benchmark`: works. The brackish case fails only for the lowest pump guess
    (2*pi + 2 bar = 6.7 bar).
  - `test_precipitation` has 2 failures (trace Brucite flows), which also fail on unmodified
    HEAD.
  - Analysis scripts' `file_key`s (`ro_retentate.pH`, ...) read result files from old runs and
    are unchanged.

### M5 (follow-up, separate): MVC without translators

- Check whether the MVC evaporator and compressor can run on MCAS plus a water-only enthalpy
  model. If they can, remove `translator_utils.py` entirely.

## Risks and open questions

- Per-node `B_balance` keeps the flux equations intact, so permeate neutrality should not break
  WaterTAP's RO `initialize`.
  - Interface neutrality replaces the balancing ion's polarization equation, which still changes
    the structure `initialize` expects; the feed-side pre-solve may need an override to stay
    square. The fallback is `K_balance`.
  - `B_balance` may need to be fixed at `B_comp` during the pre-solve, with neutrality
    deactivated, and then released.
- If the fixed-B ions are already near neutral, `B_balance` is poorly determined: a small
  imbalance gives a large B swing. Bound `B_balance` (e.g. 0 to 100× `B_comp`) and report it.
- Per-ion element modifiers in Reaktoro must keep the property block well conditioned for trace
  ions. Check Jacobian scaling with `display_jacobian_scaling()` in M3.
- Scaling of per-ion `B_comp` and fluxes for trace ions (e.g. Mn/Fe at 1 mg/L) may need explicit
  default scaling factors.
- The `fix_pe` branch work (feed DO, softening oxygen options) is separate. The conda env
  currently has reaktoro-pse main installed, not the PR #54 branch.
