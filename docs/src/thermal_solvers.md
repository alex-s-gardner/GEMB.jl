# Thermal solvers

```@meta
CurrentModule = GEMB
```

GEMB carries two schemes for advancing the subsurface temperature profile over one forcing
timestep, selected by the type of `mp.thermal_solver` rather than by a symbol (see
[`AbstractThermalSolver`](@ref)):

| | [`ExplicitThermal`](@ref) | [`ImplicitThermal`](@ref) |
|---|---|---|
| Scheme | Explicit finite volume | Backward Euler, Thomas algorithm |
| Stability | Conditional — Von Neumann limit | Unconditional |
| Sub-steps set by | The stiffest cell in the column | [`THERMAL_IMPLICIT_DT_TARGET`](@ref) alone |
| Sub-steps buy | Stability | Accuracy |
| Order in time | First | First |
| Default | Yes | |

`ExplicitThermal` is the default and the only scheme the synthetic regression fingerprints are
pinned to. This page is the measured record behind that choice: which scheme to use when, what
the implicit path costs, and which optimizations of it were tried and rejected. The schemes'
algebra and invariants are documented on the two `GEMB._thermal_solve!` methods.

## One explicit solver for every lower boundary

`ExplicitThermal` is one finite-volume solver, `_thermal_solve_ground!`, for all four
`lower_boundary` values. The column it advances is the snow cells over a list of nodes below them
(`_GroundNodes`), and the boundaries differ only in that list:

| `lower_boundary` | Nodes below the snow |
|---|---|
| `:ice` | one reservoir node, the deepest model cell, held at its temperature |
| `:ground` | the 10 m soil column over a reservoir at `ground_temperature_deep` |
| `:debris` | the debris cells and glacier ice over a reservoir at `ground_temperature_deep` |
| `:prescribed` | one reservoir node at the forcing's `temperature_ground` |

Every face between two cells has resistance `dz₁/(2K₁) + dz₂/(2K₂)`. The snow side of a face
between snow and soil, debris or a prescribed reservoir is taken at no more than 273.15 K; the
glacier face between firn and ice is not capped. Each run is driven by `gemb` through one of two
drivers, the glacier column or the snow-over-a-substrate column, which share this solver.
`ImplicitThermal` remains a glacier-only scheme.

## Which to use

Use the default `ExplicitThermal` unless the column develops a cell thin enough to dominate the
stability limit. Because that limit scales with the *smallest* cell, one thin layer sets the cost
of the whole column: a single 1e-4 m refrozen lens drops the limit from 832 s to 3.79 s on the
40-cell test column — a 219x sub-step increase for one cell (measured in
`test/test_calculate_temperature.jl`). The implicit count does not move at all.

That is the case `ImplicitThermal` exists for, and the only one in which it is also *faster*. On a
column with no stiff cell it is 1.5-2.4x slower (below), so unconditional stability is the reason
to select it and throughput is not.

## Measured runtime

A year of 3-hourly synthetic forcing over a 264-cell column with `heat_capacity_method =
:constant`, whole-model runtime:

| Solver | `DT_TARGET` | Runtime |
|---|---|---|
| `ExplicitThermal` | — | 2.44 s |
| `ImplicitThermal` | 1800 s (6 sub-steps) | 3.59 s |
| `ImplicitThermal` | 900 s (12 sub-steps, default) | 5.75 s |
| `ImplicitThermal` | 450 s (24 sub-steps) | 9.62 s |

So 1.5x at the coarsest usable accuracy and 2.4x at the calibrated default.

### Static condensation: 2.67x

The implicit path's nonlinearity is confined to row 1, the surface energy balance; for given
chord heat capacities rows `2 … n` are linear in the iterate (under `:constant` they are linear
outright; under the default `:CuffeyPaterson` an outer loop updates the chords). Re-eliminating them once
per Newton iteration was wasted work. Condensing the interior **bottom-up, once per sub-step**
reduces each row to an affine function of the cell above it, so Newton iterates on a single scalar
equation in `T_1` at O(1) per iteration and one forward substitution propagates the answer back
down the column.

Measured: **15.20 s to 5.70 s (2.67x)**, with whole-model output agreeing to 1.2e-6 K and annual
melt to 3.2e-8 kg m-2 — the same converged answer to round-off, as the `Λ`-independence property
of the scheme requires. This is what the exponential-integrator idea in the design notes reduces
to in cheap form: the operator is constant across all Newton iterations of a sub-step, so it is
factorized once and reused.

### What remains

The Newton iteration itself: **4.19 iterations per sub-step solve**, over 1.12M solves. Capping the
iteration at 1 takes the run to 4.98 s, so the iteration is most of the remaining cost. It is also
irreducible — surface-only and whole-profile convergence criteria give identical counts (4.190 vs
4.190), i.e. cell 1 is always the last cell to converge.

## Rejected optimizations

Recorded so they are not retried.

**Frozen-coefficient turbulent slopes.** The `Λ` slope entering the Newton diagonal is the
analytic derivative of the tabulated fluxes, including the change of the transfer coefficients
with stability (see `_surface_energy_balance_and_slope`). A slope that holds the coefficients
fixed is cheaper and wrong: they depend on `T_surface` through the bulk Richardson number, and the
term dropped by freezing them substantially cancels the rest. Over 675 sampled surface states the
frozen-coefficient slope overshot the true derivative by up to 10x, with 9% of states outside a
factor of two; Newton then under-relaxed, more than doubled its iteration count, and hit
`THERMAL_IMPLICIT_MAX_ITERATIONS`.

**Relaxing the convergence tolerance.** Taking `THERMAL_IMPLICIT_T_TOLERANCE` from 1e-10 to
1e-3 — seven orders of magnitude, far looser than the model's other branch tolerances — cut the
pre-condensation runtime only from 15.2 s to 10.8 s.

**Sub-step halving for non-convergence.** The remedy Fourteau et al. (2026) Sect. 3.1.3 pairs with
their own Newton solve. Rejected here in favour of step damping; see
`THERMAL_IMPLICIT_DAMPING_FLOOR` for the comparison.

## Convergence

Linearizing the surface flux into the diagonal is not sufficient on its own — a fraction of solves
end in small limit cycles across the melting-point switches rather than converging, which is why
the iteration is damped. That measurement (39% non-convergence before damping, 0.9% after, and why
sub-step halving was rejected in favour of it) is recorded on
`GEMB.THERMAL_IMPLICIT_DAMPING_FLOOR`, the constant it justifies.

## References

- Patankar, S. V. (1980). *Numerical Heat Transfer and Fluid Flow*. Hemisphere Publishing.
- Versteeg, H. K. & Malalasekera, W. (2007). *An Introduction to Computational Fluid Dynamics:
  The Finite Volume Method*, 2nd ed. Pearson, Ch. 8.
- Thomas, L. H. (1949). *Elliptic Problems in Linear Difference Equations over a Network*.
  Watson Scientific Computing Laboratory, Columbia University.
- Fourteau, K., Brondex, J., Cancès, C., and Dumont, M. (2026). Numerical strategies for
  representing Richards' equation and its couplings in snowpack models. *Geosci. Model Dev.*
  19, 3193-3212.
