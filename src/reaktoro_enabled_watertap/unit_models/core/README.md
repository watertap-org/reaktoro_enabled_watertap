# Multi-component RO model (`ReverseOsmosis1DMCAS`)

`reverse_osmosis_1D_mcas.py` is a small extension of WaterTAP's `ReverseOsmosis1D`. We
override only what multi-component (MCAS) feeds need. Everything else is WaterTAP's
model, so WaterTAP's documentation still applies to geometry, pressure drop, mass
transfer coefficients and costing.

Changes relative to WaterTAP:

1. **Molar basis support.** MCAS with `material_flow_basis="molar"` works.
2. **Relaxed solute flux bounds.** Trace ions with low B are allowed.
3. **Per-node charge balance (optional).** Permeate and membrane interface are electroneutral at
   every node, not just in the mixed permeate.

The defaults (`charge_balance=None`, mass basis) reproduce WaterTAP behavior.

Seawater osmotic pressure, viscosity and density for MCAS live in a separate module,
[`property_models/multicomp_aq_sol_prop_pack.py`](../../property_models/multicomp_aq_sol_prop_pack.py).
See [Property package](#property-package).

## Notation

| Symbol | Meaning | Model variable |
|---|---|---|
| $x$ | node along the channel (finite element) | `difference_elements` |
| $J_w$ | water mass flux, kg/m²/s | `flux_mass_phase_comp[t,x,"Liq","H2O"]` |
| $J_j$ | solute mass flux, kg/m²/s | `flux_mass_phase_comp[t,x,"Liq",j]` |
| $A$ | water permeability | `A_comp` |
| $B_j$ | solute permeability, m/s | `B_comp[t,j]` |
| $B^{bal}_{j}(x)$ | per-node permeability of a charge balancing ion | `B_balance[t,x,j]` |
| $c^{b}_j, c^{m}_j, c^{p}_j$ | mass concentration (kg/m³) in bulk, at membrane interface, in permeate | `conc_mass_phase_comp` on `feed_side.properties`, `feed_side.properties_interface`, `permeate_side` |
| $M_j$ | molecular weight, kg/mol | `mw_comp` |
| $z_j$ | ion charge | component `charge` |
| $K_j$ | mass transfer coefficient | `feed_side.K` |
| $\rho_w$ | solvent density | `dens_solvent` |
| $\pi$ | osmotic pressure | `pressure_osm_phase` |

## WaterTAP equations we build on (unchanged)

Solution-diffusion transport, for each node $x$:

$$J_w = A\,\rho_w\left[(P^b - P^p) - (\pi^m - \pi^p)\right]$$

$$J_j = B_j\,(c^m_j - c^p_j)$$

`eq_flux_mass`

Concentration polarization (film model) for each solute, with $j_w = J_w/\rho_w$:

$$c^m_j = c^b_j\,e^{j_w/K_j} - \frac{J_j}{j_w}\left(e^{j_w/K_j} - 1\right)$$

`eq_concentration_polarization`

The mass transfer coefficient is computed per ion from that ion's diffusivity $D_j$:

$$K_j\,d_h = D_j\,Sh_j,\qquad Sh_j = 0.46\,(Re\,Sc_j)^{0.36},\qquad Sc_j = \frac{\mu}{\rho D_j}$$

Ions with low diffusivity (Ca²⁺, Mg²⁺ about $0.7\times10^{-9}$ m²/s) therefore polarize more
than Na⁺ or Cl⁻. For the brackish test case at about 61% recovery, the CP modulus is 1.11 for Ca²⁺
and 1.06 for Cl⁻. The old single-TDS model used 1.07 for all ions. $\pi$ and $\mu$ come from
the property package, so the seawater property options feed straight into $J_w$, $Re$ and
$Sc_j$.

## 1. Molar basis support

WaterTAP's RO assumes material flow terms are on a mass basis. With MCAS on a molar basis,
the feed side `mass_transfer_term` is in mol/s/m. The flux and `mass_transfer_phase_comp`
stay on a mass basis, so we convert with $M_j$, the same way WaterTAP's
`StoichiometricReactor` does:

$$\dot m^{transfer}_j = -\,\dot n^{term}_j\,M_j$$

`eq_mass_transfer_term`

$$J_j\,A_{mem} = -\,\dot n^{term}_j\,M_j\,L$$

`eq_mass_flux_equal_mass_transfer`

The permeate-side connection (`eq_connect_mass_transfer`) and `eq_permeate_production` are
written on the material basis of the property package (`get_material_flow_terms`), so the
same equations hold for mass and molar bases. On a mass basis $M_j$ is replaced by 1 and the
equations are identical to WaterTAP's.

Supporting changes, none of which alter the physics:

- **Initial guesses.** `MCASMembraneChannel1DBlock` renames `flow_mol_phase_comp` state args
  to `flow_mass_phase_comp`, calls WaterTAP's guess routines, then renames them back.
- **Permeate mass flows.** `flow_mass_phase_comp` on permeate blocks is built eagerly, so
  WaterTAP scaling can find it.
- **Unused first permeate node.** On the first permeate node (not used by the 1D RO), the
  mass/mol conversion constraint is deactivated, so it does not add free mole flows.
- **Scaling.** Molar mass transfer terms get scaling factors (`_scale_molar_mass_transfer`).

## 2. Relaxed solute flux bounds

WaterTAP sets lower bounds of $10^{-8}$ kg/m²/s on solute flux and $10^{-5}$ on solute
recovery. Those values are sized for NaCl. Minor ions with low B (SO₄²⁻, Ca²⁺, Mg²⁺) fall
below them and make the problem infeasible, so for all solutes both lower bounds are set to 0.

## 3. Per-node charge balance (`charge_balance` config)

### Why

With independent $B_j$ per ion, nothing keeps the permeate neutral. WaterTAP's
option enforces neutrality only on the **mixed** permeate (`eq_electroneutrality_permeate`),
so each node can still carry net charge. The film model for each ion is also solved
independently, so the membrane interface is not neutral either. We enforce neutrality at
**each node**, both in the permeate and at the interface. The mixed-permeate constraint then
follows automatically and is deactivated.

### Permeate neutrality

For every node $x$:

$$\sum_{j\,\in\,ions} \frac{z_j\,J_j(x)}{M_j} = 0$$

`eq_electroneutrality_permeate_node`

To close it, the balancing ion(s) $k$ get a free per-node permeability. Their WaterTAP flux
equation (`eq_flux_mass`) is deactivated and replaced by

$$J_k(x) = B^{bal}_k(x)\,\big(c^m_k(x) - c^p_k(x)\big)$$

`eq_flux_mass_balance`

`B_balance` is initialized at `B_comp` with bounds $[0, 10^{-3}]$ m/s. All other ions keep
their fixed $B_j$.

**Single ion mode** `{"ion": "Cl_-"}`: one new variable ($B^{bal}_{Cl}$) and one new
equation (neutrality) per node. The balancing ion's B absorbs the entire charge imbalance.

**Pair mode** `{"cation": "Na_+", "anion": "Cl_-", "ratio": r}`: a single balancing
ion can be driven to very high transport, for example when a lot of divalent cation must be
offset. In pair mode a cation and an anion share the correction instead. Each starts from its
own `B_comp`, and we define the charge flux correction relative to that (mol charge/m²/s):

$$q_k(x) = \frac{z_k\,\big(B^{bal}_k(x) - B_k\big)\big(c^m_k - c^p_k\big)}{M_k}$$

`charge_flux_correction`

with the split

$$q_{cation}(x) = r\;q_{anion}(x)$$

`eq_charge_balance_split`

If $I(x)$ is the charge imbalance with both ions at their `B_comp`, then neutrality gives
$q_{anion} = -I/(1+r)$ and $q_{cation} = -r\,I/(1+r)$. With $r = 1$, a $-1$ imbalance is
fixed by $+0.5$ from more Na⁺ passing and $+0.5$ from less Cl⁻ passing, instead of $+1$ from
Na⁺ alone. `charge_balance_ratio` is a fixed Var, so it can be unfixed or changed later.
Pair mode adds 2 variables and 2 equations per node.

### Interface neutrality

Only with `concentration_polarization_type=calculated` (with no CP or a fixed CP modulus, the
interface is set by the bulk or by the user). For every node:

$$\sum_{j\,\in\,ions} \frac{z_j\,c^m_j(x)}{M_j} = 0$$

`eq_electroneutrality_interface_node`

This **replaces** the polarization equation of one ion: the balancing ion in single mode, or
the anion in pair mode. That ion's interface concentration is then whatever makes the
interface neutral, rather than its own film model result. All other ions keep the film model.

### Summary of replaced and added constraints (per node $x$)

| | Deactivated (WaterTAP) | Added |
|---|---|---|
| Always | `eq_electroneutrality_permeate` (mixed permeate) | |
| Single ion $k$ | `eq_flux_mass[k]` | `B_balance[k]`, `eq_flux_mass_balance[k]`, `eq_electroneutrality_permeate_node` |
| Pair $(c, a)$ | `eq_flux_mass[c]`, `eq_flux_mass[a]` | `B_balance[c,a]`, `eq_flux_mass_balance[c,a]`, `eq_electroneutrality_permeate_node`, `eq_charge_balance_split` |
| Calculated CP | `eq_concentration_polarization[k]` (single) or `[a]` (pair) | `eq_electroneutrality_interface_node` |

Degrees of freedom are unchanged.

### Initialization

`initialize_build` first runs WaterTAP's initialization with the charge balance switched off:
`B_balance` fixed at `B_comp`, polarization equations active for all ions, neutrality
constraints off. It then switches the charge balance on and re-solves the unit with the inlet
state fixed. A failure raises `InitializationError`. Scaling for the new variables and
constraints is set in `_scale_charge_balance`.

### Limitations

- Solution-diffusion transport only. SKK raises `ConfigurationError`.
- The model is a naive charge balance: no electromigration or Donnan terms. Neutrality is
  imposed, not predicted.
- `B_balance` is bounded at $10^{-3}$ m/s. If the imbalance would need more, the problem is
  infeasible, which usually means the fixed B values are inconsistent. Pair mode helps here.

## Property package

`reaktoro_enabled_watertap.property_models.multicomp_aq_sol_prop_pack.MCASParameterBlock`
is a drop-in subclass of WaterTAP MCAS. Its defaults are identical to WaterTAP's. It adds:

| Option | Values | Equation |
|---|---|---|
| `osmotic_pressure_calculation` | `ideal` (van't Hoff, default), `seawater` | $\pi = \phi(S,T)\,\dfrac{S}{(1-S)\,M_{TDS}}\,\rho_w R T$ |
| `viscosity_calculation` | `constant` (default), `seawater` | $\mu = \mu_w(T)\left[1 + A(T)\,S + B(T)\,S^2\right]$ |
| `density_calculation` (WaterTAP) | `constant`, `seawater` | Sharqawy density |

Here $S$ is the total solute mass fraction, $M_{TDS} = 31.4038$ g/mol is the average sea-salt
particle weight, and $\phi$ is the Sharqawy et al. (2010) osmotic coefficient. These are the
same correlations as WaterTAP's `SeawaterParameterBlock`, and they match it for NaCl at
equal TDS.

The correlations assume sea-salt composition. For waters rich in divalent ions (sulfate,
bicarbonate), the real particle count per gram of TDS is lower. For the USDA brackish test
water, the seawater option gives about 15% higher $\pi$ than van't Hoff.

## Usage

```python
from reaktoro_enabled_watertap.property_models.multicomp_aq_sol_prop_pack import (
    MCASParameterBlock, DensityCalculation, OsmoticPressureCalculation,
    ViscosityCalculation,
)
from reaktoro_enabled_watertap.unit_models.core.reverse_osmosis_1D_mcas import (
    ReverseOsmosis1DMCAS,
)

m.fs.properties = MCASParameterBlock(
    **mcas_config,  # solute_list, mw_data, charge, diffusivity_data, ...
    material_flow_basis="molar",
    density_calculation=DensityCalculation.seawater,
    osmotic_pressure_calculation=OsmoticPressureCalculation.seawater,
    viscosity_calculation=ViscosityCalculation.seawater,
)
m.fs.ro = ReverseOsmosis1DMCAS(
    property_package=m.fs.properties,
    concentration_polarization_type=ConcentrationPolarizationType.calculated,
    mass_transfer_coefficient=MassTransferCoefficient.calculated,
    pressure_change_type=PressureChangeType.calculated,
    has_pressure_change=True,
    charge_balance={"cation": "Na_+", "anion": "Cl_-", "ratio": 1.0},
    # or charge_balance={"ion": "Cl_-"}
)
```

`MultiCompROUnit` (`unit_models/multi_comp_ro_unit.py`) wraps this model with pump/ERD,
per-ion `B_comp` (default 0.126 LMH), `charge_balance={"ion": "Cl_-"}` by default, and
Reaktoro scaling at the membrane interface.

Tests: `core/tests/test_reverse_osmosis_1D_mcas.py` (basis) and
`core/tests/test_reverse_osmosis_1D_mcas_charge_balance.py` (charge balance).
