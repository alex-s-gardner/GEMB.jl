# Number of trailing cycles the drift criterion regresses over. Ten is enough for the slope
# to see through the seasonal limit cycle the column settles into without being so long that
# early transient cycles keep polluting the window.
const SPINUP_DRIFT_WINDOW = 10


"""
    _SpinupTracker(delta_tolerance, drift_tolerance)

Step-and-trend convergence bookkeeping for one scalar diagnostic of the column.

One of these per convergence *quantity* (column-mean density, firn air content), so the two
share this logic rather than each carrying its own copy of the history, the step, the drift
regression, the `NaN` sentinels and the abstention rule.

Either tolerance may be `nothing`, meaning "not requested"; a tracker with both unset is inert
and [`_is_satisfied`](@ref) returns `true` for it, which is what makes the criteria conjunctive
without special-casing the unused ones.

This factors out the *per-quantity* bookkeeping — the history, the step, the drift regression, the
`NaN` sentinels and the abstention rule — and nothing more. Adding a third quantity still touches
`gemb_spinup`'s signature, the `drift_window` guard, the `checking` disjunction, the
`_is_satisfied` conjunction, the verbose message, the `@info` summary, and both ends of
`_attach_spinup_provenance`. Turning the criteria into a collection would fix that; the shape here
is deliberately the smaller change, appropriate while there are two quantities.
"""
mutable struct _SpinupTracker
    delta_tolerance::Union{Nothing,Float64}
    drift_tolerance::Union{Nothing,Float64}
    history::Vector{Float64}
    final_delta::Float64
    final_drift::Float64
end

_SpinupTracker(delta_tolerance, drift_tolerance) = _SpinupTracker(
    delta_tolerance === nothing ? nothing : Float64(delta_tolerance),
    drift_tolerance === nothing ? nothing : Float64(drift_tolerance),
    Float64[], NaN, NaN)

# Whether this quantity is being tested at all.
_is_checking(t::_SpinupTracker) =
    t.delta_tolerance !== nothing || t.drift_tolerance !== nothing

"""
    _update!(t::_SpinupTracker, value, drift_window)

Record this cycle's `value` and refresh the tracker's step and drift measures.

The step is computed unconditionally once there is a previous cycle to compare against, but the
drift regression is only run when its tolerance was requested *and* the window is full — the
slope of a partial window is not the slope the criterion is about.

Callers must skip this entirely for an inert tracker (`_is_checking` false) — Julia evaluates
arguments eagerly, so guarding *inside* here would still pay for whatever integral produced
`value`. The `gemb_spinup` loop does exactly that.
"""
function _update!(t::_SpinupTracker, value::Float64, drift_window::Int)
    # The step needs the previous cycle's value, which is the last thing pushed — so it is read
    # from `history` rather than mirrored in a second field that could desynchronize.
    isempty(t.history) || (t.final_delta = abs(value - t.history[end]))
    push!(t.history, value)
    if t.drift_tolerance !== nothing && length(t.history) >= drift_window
        t.final_drift = abs(_least_squares_slope(t.history, drift_window))
    end
    return nothing
end

"""
    _is_satisfied(t::_SpinupTracker) -> Bool

Whether every criterion this tracker was given currently holds. `true` for an inert tracker
(nothing was asked of it), and `false` while a requested measure is still `NaN` — an unmet
criterion must not pass by abstention.
"""
function _is_satisfied(t::_SpinupTracker)
    delta_ok = t.delta_tolerance === nothing ||
               (!isnan(t.final_delta) && t.final_delta < t.delta_tolerance)
    drift_ok = t.drift_tolerance === nothing ||
               (!isnan(t.final_drift) && t.final_drift < t.drift_tolerance)
    return delta_ok && drift_ok
end

"""
    spinup_drift_fac_per_year(cf, mp) -> Float64

The default firn-air-content drift tolerance of [`gemb_spinup`](@ref) [m of air per year]: the mean
snowfall of `cf` (`cf.accumulation_mean`, kg m-2 yr-1) in metres of ice per year, times
`$SPINUP_DRIFT_FAC_BURIAL_FRACTION`, held between `$SPINUP_DRIFT_FAC_PER_YEAR_MIN` and
`$SPINUP_DRIFT_FAC_PER_YEAR`. It is `$SPINUP_DRIFT_FAC_PER_YEAR` wherever the snowfall exceeds
$(round(Int, SPINUP_DRIFT_FAC_PER_YEAR / SPINUP_DRIFT_FAC_BURIAL_FRACTION * 917)) kg m-2 yr-1 at the
default ice density, and reaches `$SPINUP_DRIFT_FAC_PER_YEAR_MIN` at about
$(round(Int, SPINUP_DRIFT_FAC_PER_YEAR_MIN / SPINUP_DRIFT_FAC_BURIAL_FRACTION * 917)) kg m-2 yr-1. A
forcing without a finite positive mean snowfall takes the upper bound.
"""
function spinup_drift_fac_per_year(cf, mp::ModelParameters)
    a = cf.accumulation_mean
    (isfinite(a) && a > 0) || return SPINUP_DRIFT_FAC_PER_YEAR
    return clamp(SPINUP_DRIFT_FAC_BURIAL_FRACTION * a / mp.density_ice,
                 SPINUP_DRIFT_FAC_PER_YEAR_MIN, SPINUP_DRIFT_FAC_PER_YEAR)
end

"""
    gemb_spinup(profile, cf, mp; simulation_years_maximum=$SPINUP_SIMULATION_YEARS_MAXIMUM,
                convergence_delta_density=nothing, convergence_drift_density=nothing,
                convergence_delta_fac=nothing, convergence_drift_fac=nothing,
                convergence_drift_fac_per_year=missing,
                drift_window=$SPINUP_DRIFT_WINDOW, drift_window_closeoff_fraction=nothing,
                require_convergence=false, verbose=false)

Run GEMB for multiple spinup cycles to reach quasi-steady state.

Forces `output_frequency=:last` internally to minimize memory usage during spinup.
Returns the spun-up profile DimStack.

Convergence is judged on **column-mean density**, on whole-column **firn air content**, or on
both — see the criteria below. Either quantity is averaged or integrated over the whole column,
which is a fair comparison at every cycle because the column depth is fixed for the run (chosen
by [`initialize_profile`](@ref), held by [`trim_bottom!`](@ref)).

**Which quantity to converge is an application question, not a detail.** Column-mean density and
firn air content are not interchangeable tolerances on the same thing. They are related by
`FAC = Σ dz·(ρᵢ − ρ)/ρᵢ`, so at fixed total depth `Z`, `∂FAC/∂ρ̄ = −Z/ρᵢ`: **the FAC residual a
given density tolerance admits is proportional to the depth of the column.** Measured across a
21-site synthetic fleet, `convergence_delta_density = 1e-3` admits 0.02 mm of FAC drift in a
14 m column and 0.23 mm in a 212 m one — a 12x spread, loosest exactly at the deep, cold sites.
Work that reads FAC directly, such as altimetry requiring no residual trend in firn air, should
therefore converge on FAC and not rely on a density tolerance to imply it.

# Provenance
The returned profile carries a metadata `NamedTuple` (accessible via
`DimensionalData.metadata(profile)`) recording how the spinup ran and which
climatology it used: `spinup_cycles`, `spinup_converged`,
`spinup_final_delta_density`, `spinup_final_drift_density`,
`spinup_final_delta_fac`, `spinup_final_drift_fac`, the spinup extent
(`spinup_simulation_years_maximum` as requested, `spinup_years_per_cycle`,
`spinup_years_simulated`), the convergence
parameters (`spinup_max_iterations`, `spinup_convergence_delta_density`,
`spinup_convergence_drift_density`, `spinup_convergence_delta_fac`,
`spinup_convergence_drift_fac` [m per cycle] and `spinup_convergence_drift_fac_per_year` [m per
year], `spinup_drift_window` — the window in force, after any
`drift_window_closeoff_fraction` scaling — and `spinup_drift_window_closeoff_fraction`),
`spinup_smb_rate` (mean surface mass balance over the final cycle [m of ice per
year] from the surface fluxes, positive under accumulation — see
[`_cycle_smb_rate`](@ref); `NaN` if undeterminable), and the climatology
fields copied forward from `cf` (`climatology_window_start`,
`climatology_window_stop`, `climatology_n_years`, `climatology_steps_per_year`).
This provenance is propagated onto the [`gemb`](@ref) output when the spun-up
profile is used to start a transient run.

# Convergence criteria

Four independent tests, any subset of which may be requested. Every criterion given must
hold — they are conjunctive, so adding one can only make convergence stricter, never looser.
Two quantities (density, FAC) times two forms:

- **Step** (`convergence_delta_*`): exit when the absolute change between consecutive cycles
  is below this value. Cheap, but a column creeping steadily at just under the tolerance
  passes it while still drifting.
- **Drift** (`convergence_drift_*`): exit when the magnitude of the least-squares slope
  against cycle number, over the trailing `drift_window` cycles, is below this value. This is
  the trend test the step test cannot make: it distinguishes a column oscillating about a
  settled mean (slope ≈ 0) from one still evolving monotonically, and by using every point in
  the window it is not fooled by a single anomalous cycle. Inactive until `drift_window`
  cycles have run.

Units follow the quantity: density criteria are [kg/m³] and [kg/m³ per cycle], FAC criteria are
[m of air] and [m of air per cycle]. A useful FAC tolerance is therefore numerically much
smaller than a density one — millimetres of air, not thousandths of a kg/m³ (see the depth
scaling above).

When no criterion is given, the spinup exits once the drift of firn air content falls below
[`spinup_drift_fac_per_year`](@ref) of the forcing over the trailing `drift_window` cycles, and
stops at the `simulation_years_maximum` ceiling ($SPINUP_SIMULATION_YEARS_MAXIMUM simulated years) if
it has not. That tolerance is $SPINUP_DRIFT_FAC_PER_YEAR m of air per year on glaciers and in the
percolation zone, and tightens to as little as $SPINUP_DRIFT_FAC_PER_YEAR_MIN m per year where the
snowfall is low and the firn relaxes slowly. Any criterion given replaces it. Pass `convergence_drift_fac_per_year = nothing` and no other criterion to run to the
ceiling without a convergence test.

# Keyword arguments
- `simulation_years_maximum`: ceiling on the spinup, as a span of **simulated years** (default
  $SPINUP_SIMULATION_YEARS_MAXIMUM). The cycle ceiling follows from the cycle length,

      max_iterations = max(1, ceil(Int, simulation_years_maximum / years_per_cycle))

  with `years_per_cycle` measured from `cf` (see [`_years_per_cycle`](@ref)). The spinup exits
  after that many cycles even if convergence has not been reached. Expressing the ceiling in
  years rather than cycles keeps it meaning a fixed amount of spinup: the same cycle count on a
  climatology of a different length is a different amount of simulated time.

  `ceil` makes the budget a floor — a partial cycle cannot be run, so covering the request takes
  the next whole cycle. A cycle of 365 days is slightly shorter than a year
  ($(SECONDS_PER_YEAR / 86400) days), so an integer year budget on such a forcing rounds up: 3
  years over a 365-day cycle runs 4 cycles, not 3. Ask for `n * years_per_cycle` to get exactly
  `n` cycles.
- `convergence_delta_density`, `convergence_drift_density`: density criteria, see above.
- `convergence_delta_fac`, `convergence_drift_fac`: whole-column firn-air-content criteria
  ([`firn_air_content`](@ref)), see above.
- `convergence_drift_fac_per_year`: the firn-air-content drift criterion as a rate [m of air per
  year], converted to `convergence_drift_fac` [m per cycle] with the cycle length of `cf`. The
  default, `missing`, is [`spinup_drift_fac_per_year`](@ref) of `cf` when no other criterion is
  given and none otherwise; `nothing` is none. Cannot be combined with `convergence_drift_fac`.
- `base_temperature`: `:fixed` holds the base at the temperature of `profile`; `:zero_flux` (the
  default, `mp.spinup_base_temperature`) moves the column below the active layer each cycle toward
  the temperature at which no net heat crosses the base (see [`_zero_flux_base_update!`](@ref)),
  and adds a criterion: the least-squares trend of the base temperature over the last
  `drift_window` cycles must be under `base_temperature_tolerance`.
- `base_temperature_tolerance`: that trend [K per cycle] (default
  $SPINUP_BASE_TEMPERATURE_TOLERANCE). Must be positive.
- `drift_window`: trailing cycles the drift slope is fitted over (default
  $SPINUP_DRIFT_WINDOW). Must be ≥ 2. Shared by both drift criteria and the base trend. The
  lower bound of the window when `drift_window_closeoff_fraction` is set.
- `drift_window_closeoff_fraction`: scale the drift window to the column's firn residence time
  (default `nothing`: the window is `drift_window`). When set, the window is

      max(drift_window, ceil(Int, drift_window_closeoff_fraction * a / years_per_cycle))

  where `a` is the [`close_off_age`](@ref) of the input `profile` in years, fixed for the whole
  spinup; an open column uses `drift_window`. FAC relaxes on roughly the close-off age, so a
  fixed window that suits a temperate column is short, and its slope noisy, on a cold
  low-accumulation one (see `docs/src/physics_notes.md`). This is a scale for the FAC criterion;
  column-mean density also carries densification below close-off, which is slower. Needs
  `initialize_age = :steady_state` (the default) so the input profile carries a real age, and
  a ceiling of at least the window: a longer window could never be filled, so it is an error.
- `require_convergence`: throw an error, instead of returning the profile, when the requested
  criteria are not met by the `simulation_years_maximum` ceiling. Requires at least one
  criterion. Without it, an unconverged spinup returns its profile with
  `spinup_converged = false` in the provenance and logs a warning.
- `verbose`: print a convergence message when early exit occurs.
- `thermal_workspace`: reusable thermal-solve scratch, shared across every cycle of this
  spinup. One belongs to one column; give each concurrent thread its own
  (see [`ThermalWorkspace`](@ref)).

"""
function gemb_spinup(profile::DimStack, cf::ClimateForcing, mp::ModelParameters;
                     simulation_years_maximum::Real=SPINUP_SIMULATION_YEARS_MAXIMUM,
                     convergence_delta_density=nothing,
                     convergence_drift_density=nothing,
                     convergence_delta_fac=nothing,
                     convergence_drift_fac=nothing,
                     convergence_drift_fac_per_year=missing,
                     drift_window::Int=SPINUP_DRIFT_WINDOW,
                     drift_window_closeoff_fraction::Union{Nothing,Real}=nothing,
                     require_convergence::Bool=false,
                     base_temperature::Symbol=mp.spinup_base_temperature,
                     base_temperature_tolerance::Real=SPINUP_BASE_TEMPERATURE_TOLERANCE,
                     verbose::Bool=false,
                     thermal_workspace::ThermalWorkspace=ThermalWorkspace(),
                     column_workspace::ColumnWorkspace=ColumnWorkspace())

    mp.lower_boundary === :prescribed && throw(ArgumentError("lower_boundary = :prescribed " *
        "has no state to spin up beyond the snow, which a seasonal site does not carry " *
        "between years; start from `initialize_profile`"))
    if _has_ground_column(mp)
        (convergence_delta_density === nothing && convergence_drift_density === nothing &&
         convergence_delta_fac === nothing && convergence_drift_fac === nothing &&
         (ismissing(convergence_drift_fac_per_year) || convergence_drift_fac_per_year === nothing) &&
         drift_window_closeoff_fraction === nothing) ||
            throw(ArgumentError("lower_boundary = :ground converges on the deep-soil " *
                "temperature; call gemb_spinup_ground for its criteria"))
        return gemb_spinup_ground(profile, cf, mp; simulation_years_maximum,
            require_convergence, verbose, thermal_workspace, column_workspace)
    end

    base_temperature in (:fixed, :zero_flux) || throw(ArgumentError(
        "base_temperature must be :fixed or :zero_flux, got :$(base_temperature)"))
    base_temperature_tolerance > 0 || throw(ArgumentError(
        "base_temperature_tolerance must be positive, got $(base_temperature_tolerance)"))
    adapting = base_temperature === :zero_flux
    years_per_cycle = _years_per_cycle(cf)
    years_per_cycle > 0 ||
        error("forcing has non-positive cycle length ($years_per_cycle yr); cannot size the spinup")
    if ismissing(convergence_drift_fac_per_year)
        given = convergence_delta_density !== nothing || convergence_drift_density !== nothing ||
                convergence_delta_fac !== nothing || convergence_drift_fac !== nothing
        convergence_drift_fac_per_year = given ? nothing : spinup_drift_fac_per_year(cf, mp)
    end
    if convergence_drift_fac_per_year !== nothing
        convergence_drift_fac === nothing || throw(ArgumentError(
            "give convergence_drift_fac [m per cycle] or convergence_drift_fac_per_year " *
            "[m per year], not both"))
        convergence_drift_fac = convergence_drift_fac_per_year * years_per_cycle
    end

    require_convergence && convergence_delta_density === nothing &&
        convergence_drift_density === nothing && convergence_delta_fac === nothing &&
        convergence_drift_fac === nothing &&
        throw(ArgumentError("require_convergence needs at least one convergence criterion"))

    drifting = convergence_drift_density !== nothing || convergence_drift_fac !== nothing
    if drifting && drift_window < 2
        error("drift_window must be at least 2 to fit a slope, got $drift_window")
    end

    # The ceiling is a span of simulated time, so it means the same amount of spinup whatever the
    # cycle length; a cycle count would not. `ceil` because the budget is a floor on simulated
    # years: a partial cycle cannot be run, so covering the request takes the next whole one.
    simulation_years_maximum > 0 ||
        error("simulation_years_maximum must be positive, got $simulation_years_maximum")
    max_iterations = max(1, ceil(Int, simulation_years_maximum / years_per_cycle))

    window = drift_window
    if drift_window_closeoff_fraction !== nothing
        drift_window_closeoff_fraction > 0 ||
            error("drift_window_closeoff_fraction must be positive, got $drift_window_closeoff_fraction")
        window = _closeoff_drift_window(profile, drift_window, drift_window_closeoff_fraction,
                                        years_per_cycle)
        drifting && window > max_iterations &&
            error("drift window of $window cycles (close-off scaled) exceeds the " *
                  "$max_iterations-cycle ceiling, so the drift criterion could never be judged; " *
                  "raise simulation_years_maximum to at least $(window * years_per_cycle) years")
    end

    # Output only the end of each cycle, except under `base_temperature = :zero_flux`, which needs the
    # cycle-mean temperature at depth and so the column at monthly intervals.
    mp_spinup = ModelParameters(;
        (field => getfield(mp, field) for field in fieldnames(ModelParameters) if field != :output_frequency)...,
        output_frequency=adapting ? :monthly : :last
    )

    current_profile = profile

    # One tracker per convergence quantity, so density and FAC share the step/drift
    # bookkeeping instead of duplicating it. Only the trailing `drift_window` entries of each
    # history are ever read, but a spinup is at most a few hundred cycles of one Float64 each,
    # so there is nothing to gain by ringbuffering them.
    rho_track = _SpinupTracker(convergence_delta_density, convergence_drift_density)
    fac_track = _SpinupTracker(convergence_delta_fac, convergence_drift_fac)

    # Convergence provenance, captured for the returned profile.
    cycles_run = 0
    converged  = false

    checking = _is_checking(rho_track) || _is_checking(fac_track)

    # Mean SMB of the most recent cycle, refreshed each pass so the equilibrated rate is to
    # hand after the loop. Recorded rather than holding the cycle's whole output stack: under
    # the forced `output_frequency=:last` each cycle is a single step, so the recompute is a
    # handful of scalar sums.
    smb_rate = NaN
    # Under `base_temperature = :zero_flux`: each cycle's base temperature and the cycle-mean temperature
    # just below the active layer it produced [K], the magnitude of their difference, and the base
    # temperature each cycle leaves [K].
    base_history = Tuple{Float64,Float64}[]
    base_steps = Float64[]
    base_values = Float64[]
    base_drift = NaN

    for cycle in 1:max_iterations
        cycles_run = cycle
        out = gemb(current_profile, cf, mp_spinup; thermal_workspace, column_workspace)
        current_profile = gemb_profile(out)
        smb_rate = _cycle_smb_rate(out, cf, mp)
        if adapting
            push!(base_steps, _zero_flux_base_update!(current_profile, out, base_history, mp))
            push!(base_values, parent(current_profile[:temperature])[end])
            length(base_values) >= window && (base_drift = abs(_least_squares_slope(base_values, window)))
        end

        checking || adapting || continue

        # Guarded at the call site, not inside `_update!`: Julia evaluates arguments eagerly, so
        # an unguarded call would run the `firn_air_content` integral (and the density average) on
        # every cycle of every spinup regardless of what was requested — including on the default
        # path, which asks for neither FAC measure.
        _is_checking(rho_track) &&
            _update!(rho_track, _column_mean_density(current_profile), window)
        _is_checking(fac_track) &&
            _update!(fac_track, _column_fac(current_profile, mp), window)

        # Conjunctive across every requested criterion. Each reports `nothing` while it lacks
        # the cycles to judge, which is distinct from reporting "not converged": an unmet
        # criterion must not be able to pass by abstention, so a `nothing` blocks convergence.
        base_ok = !adapting || base_drift < base_temperature_tolerance
        if _is_satisfied(rho_track) && _is_satisfied(fac_track) && base_ok
            verbose && @info "gemb_spinup converged at cycle $cycle " *
                             "(Δρ = $(round(rho_track.final_delta, digits=4)) kg/m³, " *
                             "ρ drift = $(round(rho_track.final_drift, digits=6)) kg/m³/cycle, " *
                             "ΔFAC = $(round(fac_track.final_delta, digits=8)) m, " *
                             "FAC drift = $(round(fac_track.final_drift, digits=10)) m/cycle)"
            converged = true
            break
        end
    end

    @info "GEMB Spinup" climatology_window=(cf.climatology_window_start, cf.climatology_window_stop) cycles=cycles_run years_simulated=cycles_run*years_per_cycle converged=converged final_delta_density=rho_track.final_delta final_drift_density=rho_track.final_drift final_delta_fac=fac_track.final_delta final_drift_fac=fac_track.final_drift

    if (checking || adapting) && !converged
        summary = "gemb_spinup did not converge in $(cycles_run) cycles " *
                  "($(cycles_run * years_per_cycle) simulated years): " *
                  "Δρ = $(rho_track.final_delta), ρ drift = $(rho_track.final_drift), " *
                  "ΔFAC = $(fac_track.final_delta), FAC drift = $(fac_track.final_drift)"
        require_convergence && error(summary)
        @warn summary
    end

    return _attach_spinup_provenance(current_profile, cf;
        cycles=cycles_run, converged=converged,
        final_delta_density=rho_track.final_delta,
        final_drift_density=rho_track.final_drift,
        final_delta_fac=fac_track.final_delta,
        final_drift_fac=fac_track.final_drift,
        max_iterations=max_iterations,
        simulation_years_maximum=simulation_years_maximum,
        years_per_cycle=years_per_cycle,
        convergence_delta_density=convergence_delta_density,
        convergence_drift_density=convergence_drift_density,
        convergence_delta_fac=convergence_delta_fac,
        convergence_drift_fac=convergence_drift_fac,
        convergence_drift_fac_per_year=(convergence_drift_fac === nothing ? nothing :
            convergence_drift_fac / years_per_cycle),
        drift_window=window,
        drift_window_closeoff_fraction=drift_window_closeoff_fraction,
        smb_rate=smb_rate, base_temperature=base_temperature,
        final_base_step=isempty(base_steps) ? NaN : base_steps[end], final_base_drift=base_drift)
end

"""
    _zero_flux_base_update!(profile, out, history, mp) -> residual [K]

Move the column below the active layer of `profile` toward the temperature that lets no net heat
cross the base, given `out`, the output of the spinup cycle that produced `profile`.

The active layer reaches `percolation_depth + SPINUP_BASE_ACTIVE_MARGIN`, the deepest percolation
of the cycle plus a margin, or the bottom cell where meltwater reaches the bottom of the column. Below it the column has no heat source, so in a steady state with no
heat across the base its cycle-mean temperature is uniform, and equal to the cycle-mean
temperature `T̄` at the bottom of the active layer. The residual `T̄ − T_base` measures how far the
base is from that state, and is returned in magnitude.

Every cell below the active layer is shifted by the change in the base temperature, which keeps the
remnant of the annual wave there. After the first cycle the new base temperature is `T̄` itself. After that it is the secant root of the residual through the last two cycles,
which the base reaches in a few cycles where `T̄` alone, held near the base by conduction, would
approach it slowly. A secant step is used only when it moves the base the same way as `T̄` and
no more than `SPINUP_BASE_SECANT_LIMIT` times as far, which keeps a noisy residual from throwing
it. The base cannot exceed the melting point.

`history` holds `(T_base, T̄)` for each cycle and is appended to.
"""
function _zero_flux_base_update!(profile::DimStack, out::DimStack, history::Vector{Tuple{Float64,Float64}},
    mp::ModelParameters)
    dz = parent(profile[:dz]); T = parent(profile[:temperature])
    n = length(dz)
    T_base = T[n]
    percolation = maximum(x -> isfinite(x) ? x : 0.0, parent(out[:percolation_depth]))
    z_active = percolation + SPINUP_BASE_ACTIVE_MARGIN
    depth = -dz2z(dz)
    k = findfirst(>=(z_active), depth)
    # Where meltwater reaches the bottom of the column, no cell lies below the active layer, and the base takes the
    # cycle-mean temperature of the bottom cell itself.
    if k === nothing || k >= n
        k = n - 1
        z_active = depth[n]
    end
    T_mean = _cycle_mean_temperature(out, z_active)
    push!(history, (T_base, T_mean))
    T_new = T_mean
    if length(history) >= 2
        (x1, g1), (x2, g2) = history[end-1], history[end]
        r1, r2 = g1 - x1, g2 - x2
        if r1 != r2
            T_secant = x2 - r2 * (x2 - x1) / (r2 - r1)
            step = T_secant - x2
            (sign(step) == sign(r2) && abs(step) <= SPINUP_BASE_SECANT_LIMIT * abs(r2)) && (T_new = T_secant)
        end
    end
    δ = T_new - T_base
    for i in (k + 1):n
        T[i] = min(T[i] + δ, CtoK)
    end
    return abs(T_mean - T_base)
end

# Mean over the output times of `out` of the temperature of the cell containing depth `z` [m]. Each
# output column carries its own grid, so the cell is found per column.
function _cycle_mean_temperature(out::DimStack, z::Real)
    T = parent(out[:temperature]); dz = parent(out[:dz])
    total = 0.0; count = 0
    for j in axes(T, 2)
        top = 0.0
        for i in axes(T, 1)
            d = dz[i, j]
            isfinite(d) || break
            if top + d >= z
                total += T[i, j]; count += 1
                break
            end
            top += d
        end
    end
    count > 0 || error("no output column of the cycle reaches $(z) m")
    return total / count
end

# The drift window under `drift_window_closeoff_fraction` (see `gemb_spinup`): `fraction` of the
# close-off age of `profile` in cycles, floored at `drift_window`.
function _closeoff_drift_window(profile::DimStack, drift_window::Int, fraction::Real,
                                years_per_cycle::Real)
    age_days = close_off_age(parent(profile[:density]), parent(profile[:age]))
    isnan(age_days) && return drift_window
    return max(drift_window, ceil(Int, fraction * age_days / DAYS_PER_YEAR / years_per_cycle))
end

"""
    _cycle_smb_rate(out, cf, mp) -> m of ice per year

Mean surface mass balance over the final spinup cycle, as metres of ice per year (positive
under net accumulation).

Derived from the **surface** mass fluxes alone:

    SMB = precipitation + evaporation_condensation - runoff

in kg m-2 over the cycle, divided by `mp.density_ice` and by the cycle length. Snowfall and
rain enter through `precipitation`, deposition and sublimation through the signed
`evaporation_condensation`, and meltwater leaving the column through `runoff`; refreezing is
internal and so does not appear. This is SMB by definition, and it is a property of the
climate rather than of the column's state — spinup changes it only through the small
feedback of albedo and surface temperature on melt.

It is deliberately **not** read from `ice_flux`. That output is the basal ice flux
the fixed-depth column performs, and its negation is surface *elevation* change, which is SMB
plus a firn-air-content term (see [`trim_bottom!`](@ref) for the identity): densification
drives it as surely as accumulation does, so it equals SMB only where compaction has
equilibrated, and in general it can even carry the opposite sign — at an accumulating
synthetic site with SMB of +0.135 m ice/yr the elevation trend was -0.157 m/yr, compaction
lowering the surface faster than accumulation raised it.

A spinup cycle is one climatological year by construction ([`forcing_climatology`](@ref)),
but the length is taken from the cycle's own step count and step length rather than assumed,
so a non-annual cycle gives a correct rate rather than a silently mis-scaled one.

Returns `NaN` when the rate cannot be determined (an empty or missing flux layer, a
degenerate cycle length, or a non-finite total), which callers treat as "unavailable" rather
than as a rate of zero.
"""
function _cycle_smb_rate(out, cf::ClimateForcing, mp::ModelParameters)
    isempty(dims(out, Ti)) && return NaN
    return _smb_rate(out, _years_per_cycle(cf), mp.density_ice)
end

"""
    _years_per_cycle(cf) -> years

Length of one spinup cycle, in years: the number of forcing steps times the step length.

Not the span from the first forcing time to the last — the last step integrates a full
`time_step` of its own, which a first-to-last span omits, and dropping it would bias the length
low by one step in `n`.

A climatology built by [`forcing_climatology`](@ref) is one year long, so this is normally
within a fraction of a percent of 1. It is computed rather than assumed so that a forcing
spanning several years yields a correct cycle length instead of a silently mis-scaled one.
"""
_years_per_cycle(cf::ClimateForcing) = length(dims(cf, Ti)) * cf.time_step / SECONDS_PER_YEAR

"""
    _smb_rate(out, years, density_ice) -> m of ice per year

Mean surface mass balance of the `gemb` output `out` over a record of `years` years, as metres
of ice per year (positive under net accumulation). The flux algebra of
[`_cycle_smb_rate`](@ref), factored out so the spinup cycle and a transient run share one
definition of SMB — they differ only in which record they measure and how its length is known.

Returns `NaN` for a missing flux layer, a non-positive length, or a non-finite total.
"""
function _smb_rate(out, years::Real, density_ice::Real)
    for v in (:precipitation, :evaporation_condensation, :runoff)
        haskey(out, v) || return NaN
    end
    years > 0 || return NaN

    # Sum the whole record rather than taking its last element: these are per-output-step
    # accumulations, not running totals, so under `:last` (one step holding the cycle total)
    # and under any finer frequency alike the sum is the record total.
    tot(v) = sum(x -> isfinite(x) ? x : 0.0, parent(out[v]))
    smb_mass = tot(:precipitation) + tot(:evaporation_condensation) - tot(:runoff)
    isfinite(smb_mass) || return NaN

    return smb_mass / density_ice / years
end

# Attach spinup + climatology provenance to the spun-up profile so it is a
# self-describing artifact. Uses plain `DimStack` metadata (free-form NamedTuple);
# climatology fields are copied forward from the forcing `cf` when present.
function _attach_spinup_provenance(profile::DimStack, cf::ClimateForcing;
        cycles, converged, final_delta_density, final_drift_density,
        max_iterations, convergence_delta_density, convergence_drift_density,
        drift_window, drift_window_closeoff_fraction=nothing, smb_rate=NaN,
        simulation_years_maximum=NaN, years_per_cycle=NaN,
        final_delta_fac=NaN, final_drift_fac=NaN,
        convergence_delta_fac=nothing, convergence_drift_fac=nothing,
        convergence_drift_fac_per_year=nothing, base_temperature=:fixed, final_base_step=NaN,
        final_base_drift=NaN)
    cf_meta = DD.metadata(cf)
    _cf(key) = haskey(cf_meta, key) ? cf_meta[key] : nothing
    prov = (
        spinup_cycles = cycles,
        spinup_converged = converged,
        spinup_final_delta_density = final_delta_density,
        spinup_final_drift_density = final_drift_density,
        # FAC measures [m of air] and [m of air per cycle]. `NaN` when the FAC criteria were
        # not requested, which is distinct from a measured zero.
        spinup_final_delta_fac = final_delta_fac,
        spinup_final_drift_fac = final_drift_fac,
        # The requested budget and the cycle ceiling it resolved to, plus the cycle length that
        # converted between them. All three are needed to reproduce the run: the same budget on a
        # different climatology gives a different ceiling.
        spinup_simulation_years_maximum = simulation_years_maximum,
        spinup_years_per_cycle = years_per_cycle,
        spinup_years_simulated = cycles * years_per_cycle,
        spinup_max_iterations = max_iterations,
        spinup_convergence_delta_density = convergence_delta_density,
        spinup_convergence_drift_density = convergence_drift_density,
        spinup_convergence_delta_fac = convergence_delta_fac,
        spinup_convergence_drift_fac = convergence_drift_fac,
        spinup_convergence_drift_fac_per_year = convergence_drift_fac_per_year,
        spinup_drift_window = drift_window,
        spinup_drift_window_closeoff_fraction = drift_window_closeoff_fraction,
        # Equilibrated mean surface mass balance [m of ice per year], positive under accumulation.
        # Read by `plot_output`'s detrended height axis; `NaN` when undeterminable.
        spinup_smb_rate = smb_rate,
        # `:fixed` holds the base at its initial temperature. `:zero_flux` sets the column below the
        # active layer each cycle toward the state with no net heat across the base;
        # `spinup_final_base_step` [K] is the last cycle's residual from that state and
        # `spinup_final_base_drift` [K per cycle] the trend of the base over the drift window.
        spinup_base_temperature = base_temperature,
        spinup_final_base_step = final_base_step,
        spinup_final_base_drift = final_base_drift,
        climatology_window_start = _cf(:climatology_window_start),
        climatology_window_stop = _cf(:climatology_window_stop),
        climatology_n_years = _cf(:climatology_n_years),
        climatology_steps_per_year = _cf(:climatology_steps_per_year),
    )
    return rebuild(profile; metadata=prov)
end

# Mass-weighted mean density of the whole column [kg/m³] — total column mass over total
# column depth. Exact, and grid-independent without interpolation: the Lagrangian grid
# redistributes the same mass over the same (fixed) depth, so no spline is needed here.
# A partial-depth average would need one, because the averaging depth would then fall
# mid-cell; that is a large part of why the convergence depth is gone.
function _column_mean_density(profile::DimStack)
    dz  = parent(profile[:dz])
    rho = parent(profile[:density])
    return sum(rho[i] * dz[i] for i in eachindex(dz)) / sum(dz)
end

# Whole-column firn air content [m of air], via the same `firn_air_content` the `gemb` output
# reports, so the convergence criterion and the diagnostic cannot disagree about what FAC means.
# No depth cutoff: the column depth is fixed for the run, so the whole column is already a
# consistent domain across cycles, and a cutoff would answer a different question (see the
# depth-scaling note in `gemb_spinup`).
function _column_fac(profile::DimStack, mp::ModelParameters)
    return firn_air_content(parent(profile[:dz]), parent(profile[:density]), mp.density_ice)
end

# Least-squares slope of the last `window` history entries against cycle number, in the
# history's own units per cycle. Quantity-agnostic: density [kg/m³ per cycle] and firn air
# content [m per cycle] use the same regression.
#
# Cycles are equally spaced, so the design matrix is known a priori and the slope reduces to a
# closed form: with x centered on the window, x̄ = 0 and the slope is Σxᵢyᵢ / Σxᵢ². No
# allocation, no least-squares solve.
function _least_squares_slope(history::Vector{Float64}, window::Int)
    n = min(window, length(history))
    n < 2 && return NaN
    first_i = length(history) - n + 1
    x_mean = (n - 1) / 2                    # mean of 0:(n-1)
    sxy = 0.0
    sxx = 0.0
    y_mean = sum(@view history[first_i:end]) / n
    for k in 0:(n - 1)
        dx = k - x_mean
        sxy += dx * (history[first_i + k] - y_mean)
        sxx += dx * dx
    end
    return sxy / sxx
end
