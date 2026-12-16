"""
    ClimateSummary

Climatological summary of a [`ClimateForcing`](@ref), reduced to the handful of
scalars needed to guess a steady-state firn column. Built by
[`initialize_climate_summary`](@ref).

Every field is derived from a small, bounded number of passes over the forcing
series (one for the sums and the harmonic, plus one per iteration of the
albedo/melt fixed point — typically 1-6 in total), so building one is cheap
relative to any model integration.

# Mass balance [kg m-2 yr-1]
- `accumulation`: snowfall only — precipitation falling below
  `mp.rain_temperature_threshold`. Rain is excluded because it does not add mass
  to the column as snow.
- `rainfall`: the complement, precipitation falling as rain.
- `melt`: annual melt from a surface-energy-balance estimate (see
  [`initialize_climate_summary`](@ref)).
- `refreeze`: the part of `melt + rainfall` the column can refreeze, capped by
  one annual layer's cold content.
- `balance`: net annual mass balance, `accumulation + refreeze - melt`. **Its sign
  is the only regime discriminator**: positive buries snow and grows firn,
  non-positive exposes ice. Rainfall is not subtracted — see the note in
  [`initialize_climate_summary`](@ref).
- `accumulation_effective`: `accumulation + refreeze`, the mass flux one annual layer
  receives (it sets the latent warming and the fresh-snow density of the initial guess; the
  densification rate uses the forcing's own mean accumulation, see
  [`densification_accumulation`](@ref)).

# Temperature [K]
- `temperature_air_mean`: mean annual air temperature.
- `temperature_air_effective`: the forcing's Arrhenius-weighted mean, carried through
  from `cf.temperature_air_effective`. Used *only* where a rate factor is evaluated
  (`DensificationCoeffs`, under `mp.mean_temperature_method = :arrhenius`), never where
  a temperature is a temperature — the annual harmonic is fitted about
  `temperature_air_mean`, and the marched thermal profile is built about
  `temperature_surface_mean` (below), which is the column's actual mean state.
- `temperature_surface_mean`: mean annual *surface* (skin) temperature, from the same
  energy balance that gives `melt` — the mean of `min(T_skin, 273.15)` over the record.
  This, not `temperature_air_mean`, is the temperature the firn column's deep mean tends
  to: the column is coupled to the air only through the surface energy balance, and the
  two differ by the whole radiative and turbulent budget (at the synthetic `test_1` site
  the surface is 5.1 K *colder* than screen-level air). Capped at the melt point because
  a surface cannot be warmer; the excess is `melt`, and the column carries no enthalpy
  above `CtoK`.
- `temperature_amplitude`, `temperature_phase`: amplitude [K] and phase [rad] of
  the fitted annual cycle, `T(t) = T̄ + A·cos(ωt − φ)`.
- `temperature_synoptic_amplitude`: amplitude [K] of the day-to-day swings of air temperature
  about its seasonal course, `√2` times the standard deviation of the daily mean air temperature
  about its centred 31-day running mean. It drives the near-surface temperature gradients that
  facet grains in the initial guess ([`steady_state_profile`](@ref)).
- `latent_warming`: `LF·refreeze/(c_p·accumulation_effective)`, the mean
  warming from refreezing latent heat. It is the warming of **one annual accumulation
  layer**, so it is applied over that layer's depth rather than to the whole column; see
  [`_steady_state_temperature`](@ref).

# Other means
- `wind_speed_mean` [m s-1], `pressure_air_mean` [Pa], and the observation
  heights, carried through for the physics the marcher reuses.
"""
struct ClimateSummary
    accumulation::Float64
    rainfall::Float64
    melt::Float64
    refreeze::Float64
    balance::Float64
    accumulation_effective::Float64
    temperature_air_mean::Float64
    temperature_air_effective::Float64
    temperature_surface_mean::Float64
    temperature_amplitude::Float64
    temperature_phase::Float64
    temperature_synoptic_amplitude::Float64
    latent_warming::Float64
    wind_speed_mean::Float64
    pressure_air_mean::Float64
    temperature_observation_height::Float64
    wind_observation_height::Float64
end

"""
    initialize_climate_summary(cf::ClimateForcing, mp::ModelParameters;
                               max_albedo_passes=20) -> ClimateSummary

Reduce a climate forcing to the scalars that determine a steady-state firn
column, in a few passes over the series (one to settle each of the coupled
quantities; see the albedo note below).

Three quantities are computed simultaneously in the pass:

**Snowfall vs. rainfall.** Precipitation is partitioned as
[`calculate_accumulation`](@ref) partitions it per timestep: by the forcing's
`snowfall_fraction` where it is finite, otherwise on `mp.rain_temperature_threshold`. This matters: the forcing's `precipitation_mean` is *total*
precipitation, so using it directly counts rain as accumulating mass.

**Melt, from a surface energy balance.** At each step the skin temperature that
closes

    SW(1−α) + ε·LW↓ − εσT⁴ + QH + QE = 0

is found by Newton iteration, reusing [`turbulent_heat_flux`](@ref) for the
turbulent terms. Where that temperature would exceed the melt point, the surface
is held at `273.15 K` and the residual energy becomes melt, `Δmelt = Q·Δt/LF`.
This replaces a degree-day factor with the radiation, wind and humidity the
forcing already carries.

**The annual temperature cycle.** Three scalar accumulators give the
least-squares harmonic fit `T(t) = T̄ + A·cos(ωt − φ)`, which the marcher uses for
the damped thermal wave.

Melt depends on albedo, and albedo depends on the surface state melt helps
determine. That fixed point is *solved*, not relaxed: a secant iteration on
`g(α) = α_target(α) − α`, started at `mp.albedo_snow` and bracketed by `mp.albedo_ice`,
reaches `ALBEDO_FIXED_POINT_TOLERANCE` in about five passes where `g` has one root, and
`max_albedo_passes` is a backstop rather than the normal exit. (Plain under-relaxed
iteration needed 16–25 passes on the same sites — enough to exceed any bounded budget and
return an unconverged albedo without saying so.)

`g` need not be monotone. The feedback can hold a bright state with little melt and a dark
state with much more, and at a cold site whose melt is well below its snowfall the blend can
leave only the dark one: at five 5550–5950 m glacier bands in High Mountain Asia (−19 to
−22 °C), the only root is α 0.51–0.64 with 1.7–3.8 m w.e. yr⁻¹ of melt, and `g` is
negative at `mp.albedo_snow`. The iteration then stops at the snow end without
converging and warns; that start is the bright state, and the spinup relaxes it.

The albedo blend ([`_snow_cover_albedo`](@ref)) is continuous in the melt rate, so
a site near `b = 0` does not flip between a snow and an ice albedo. Cost is a few
passes over a vector, with no column integration.
"""
function initialize_climate_summary(cf::ClimateForcing, mp::ModelParameters;
    max_albedo_passes::Int=20)

    T_air = Float64.(parent(cf.temperature_air))
    precip = Float64.(parent(cf.precipitation))
    f_snow = parent(cf.snowfall_fraction)
    wind = Float64.(parent(cf.wind_speed))
    pressure = Float64.(parent(cf.pressure_air))
    sw = Float64.(parent(cf.shortwave_downward))
    lw = Float64.(parent(cf.longwave_downward))
    vapor = Float64.(parent(cf.vapor_pressure))

    n = length(T_air)
    n == 0 && error("initialize_climate_summary: forcing has no timesteps")

    dt = Float64(cf.time_step)                       # [s]
    dt_days = dt / 86400.0
    total_days = n * dt_days
    per_year = 365.25 / total_days                   # series total → annual rate

    T_mean = Float64(cf.temperature_air_mean)
    wind_mean = Float64(cf.wind_speed_mean)
    pressure_mean = sum(pressure) / n
    zT_obs = Float64(cf.temperature_observation_height)
    zW_obs = Float64(cf.wind_observation_height)

    # --- snowfall / rainfall split, and the annual temperature harmonic ---
    snow_total = 0.0
    rain_total = 0.0
    Σcos = 0.0
    Σsin = 0.0
    ω = 2π / SECONDS_PER_YEAR
    @inbounds for i in 1:n
        s = snowfall_mass(precip[i], T_air[i], f_snow[i], mp.rain_temperature_threshold)
        snow_total += s
        rain_total += precip[i] - s
        θ = ω * (i - 1) * dt
        Tp = T_air[i] - T_mean
        Σcos += Tp * cos(θ)
        Σsin += Tp * sin(θ)
    end

    # Least-squares harmonic: T' ≈ A·cos(ωt − φ) ⇒ A = 2/n·hypot(Σcos, Σsin).
    T_amplitude = 2.0 * sqrt(Σcos^2 + Σsin^2) / n
    T_phase = atan(Σsin, Σcos)

    accumulation = snow_total * per_year
    rainfall = rain_total * per_year

    # --- melt: solve the albedo/melt fixed point ---
    #
    # Each pass costs a sweep of the forcing, so this is solved rather than
    # relaxed. A secant iteration bracketed by the ice and snow albedos converges in
    # ~5 passes where `g(α) = target(α) − α` has one root; see the docstring for sites
    # where it has none near the snow end.
    # Under-relaxed fixed-point iteration needed 16–25 to reach the same root,
    # which silently exceeded any bounded pass budget.
    # Returns the residual alongside the melt and refreeze it was computed from, so
    # the accepted iterate's values are carried out explicitly rather than left
    # behind as closure side-effects (which would also box them).
    albedo_residual(α) = _albedo_residual(α, T_air, wind, pressure, sw, lw, vapor,
        dt, per_year, zT_obs, zW_obs, accumulation, rainfall, T_mean, mp)

    # Snow side first, and only bracket with the ice side if it does not already
    # converge: the convergence test reads the *second* point, so evaluating the ice
    # side up front spends a full forcing sweep that a cold, melt-free site never
    # needs. (Measured: 2 sweeps -> 1 at dry-cold and percolation sites; unchanged at
    # melting ones, which need the bracket anyway.)
    α1 = mp.albedo_snow
    g1, melt, refreeze, T_surface_mean = albedo_residual(α1)
    albedo = α1
    converged = abs(g1) < ALBEDO_FIXED_POINT_TOLERANCE
    α0, g0 = mp.albedo_ice, 0.0
    if !converged
        g0, _, _, _ = albedo_residual(α0)
    end
    for _ in 1:max_albedo_passes
        converged && break
        denom = g1 - g0
        abs(denom) < 1e-14 && break
        α2 = clamp(α1 - g1 * (α1 - α0) / denom, mp.albedo_ice, mp.albedo_snow)
        α0, g0 = α1, g1
        α1 = α2
        g1, melt, refreeze, T_surface_mean = albedo_residual(α1)
        albedo = α1
        converged = abs(g1) < ALBEDO_FIXED_POINT_TOLERANCE
    end
    if !converged
        @warn "initialize_climate_summary: albedo/melt fixed point did not converge; \
               the initial guess keeps the last iterate, which the spinup relaxes; the \
               albedo/melt feedback can have no consistent state near the snow albedo." albedo residual = g1
    end

    # Net annual balance. Rain does **not** appear as a loss term: it is not part of
    # `accumulation` (which is snowfall only), so the column never gained it, and
    # rain that runs off carries away only its own mass — it does not remove snow.
    # The part of it that stays is already in `refreeze`. Subtracting `rainfall`
    # here would report a site with zero melt and real snowfall as ablating purely
    # because it also rains, which inverts the scheme's only regime discriminator.
    balance = accumulation + refreeze - melt
    A_eff = accumulation + refreeze
    # Mean warming from refreezing one year of liquid water into the effective accumulation.
    # Under `:constant` this is the reference's `LF·R/(c·A_eff)`, evaluated in that grouping.
    # Under `:CuffeyPaterson` the same energy buys more warming in cold firn, so it is applied
    # as an enthalpy increment about the mean temperature rather than divided by a fixed `c`.
    latent_warming = if A_eff <= 0.0
        0.0
    elseif mp.heat_capacity_method === :constant
        LF * refreeze / (mp.heat_capacity_ice * A_eff)
    else
        add_energy_temperature(mp, T_mean, A_eff, LF * refreeze) - T_mean
    end

    return ClimateSummary(accumulation, rainfall, melt, refreeze, balance, A_eff,
        T_mean, Float64(cf.temperature_air_effective), T_surface_mean,
        T_amplitude, T_phase, _synoptic_amplitude(T_air, dt), latent_warming,
        wind_mean, pressure_mean, zT_obs, zW_obs)
end

"""
    _albedo_residual(α, ...) -> (g, melt, refreeze, T_surface_mean)

One evaluation of the albedo fixed point: the melt an albedo of `α` produces, the
refreeze that implies, and the residual `g = α_target − α` whose root the secant
iteration in [`initialize_climate_summary`](@ref) seeks.

Returns the melt, refreeze and mean surface temperature alongside the residual so the caller
keeps them consistent with the accepted albedo without re-running a forcing sweep. The surface
temperature belongs in this tuple rather than being computed separately: it depends on `α`
through the absorbed shortwave, so a value taken from any iterate but the accepted one would
describe a different surface than the melt does.
"""
function _albedo_residual(α::Real, T_air::AbstractVector{<:Real}, wind::AbstractVector{<:Real},
    pressure::AbstractVector{<:Real}, sw::AbstractVector{<:Real}, lw::AbstractVector{<:Real},
    vapor::AbstractVector{<:Real}, dt::Real, per_year::Real, zT_obs::Real,
    zW_obs::Real, accumulation::Real, rainfall::Real, T_mean::Real,
    mp::ModelParameters)

    melt, T_surface_mean = _seb_annual_melt(T_air, wind, pressure, sw, lw, vapor,
        α, dt, per_year, zT_obs, zW_obs, mp)
    refreeze = _cold_content_refreeze(melt, rainfall, accumulation, T_mean, mp)
    g = _snow_cover_albedo(accumulation + refreeze, melt, mp) - α
    return g, melt, refreeze, T_surface_mean
end

"""
    _snow_fraction(accumulation_effective, melt) -> f

Fraction of the year the surface is expected to carry snow,
`f = A_eff/(A_eff + melt)`: with no melt the surface is snow all year; with melt
far exceeding accumulation it is bare ice.

This is the single definition of the snow/ice mixing weight, used by
[`_snow_cover_albedo`](@ref) to blend the two albedos.
"""
@inline function _snow_fraction(accumulation_effective::Real, melt::Real)
    A = max(Float64(accumulation_effective), 0.0)
    M = max(Float64(melt), 0.0)
    total = A + M
    total <= 0.0 && return 1.0
    return A / total
end

"""
    _snow_fraction_from_albedo(α, mp) -> f

Recover the snow fraction from a blended albedo — the exact inverse of
[`_snow_cover_albedo`](@ref), kept adjacent to it so the pair is maintained
together.

[`_seb_annual_melt`](@ref) needs the fraction to interpolate surface roughness, but
it is called *with* a candidate albedo and *before* the melt that would determine
the fraction directly, so inverting is the only order that closes. **If the albedo
blend ever stops being linear in `f`, this inverse must change with it** — hence
one named function rather than the arithmetic inlined at the use site.
"""
@inline function _snow_fraction_from_albedo(α::Real, mp::ModelParameters)
    span = mp.albedo_snow - mp.albedo_ice
    return clamp((Float64(α) - mp.albedo_ice) / max(span, eps()), 0.0, 1.0)
end

"""
    _snow_cover_albedo(accumulation_effective, melt, mp) -> α

Annual-mean surface albedo implied by an accumulation and a melt rate, blending
`mp.albedo_snow` and `mp.albedo_ice` by the fraction of the year the surface is
expected to carry snow.

The blend is `f = A_eff / (A_eff + melt)`: with no melt the surface is snow all
year; with melt far exceeding accumulation it is bare ice. This is deliberately
**continuous**. A binary pick on the sign of the mass balance would reintroduce
exactly the threshold this scheme exists to remove — one level up, in the albedo
that determines the melt that determines the balance — and would make the whole
initialization jump discontinuously as a site crosses `b = 0`.
"""
@inline function _snow_cover_albedo(accumulation_effective::Real, melt::Real,
    mp::ModelParameters)
    f = _snow_fraction(accumulation_effective, melt)
    return f * mp.albedo_snow + (1.0 - f) * mp.albedo_ice
end

"""
    _cold_content_refreeze(melt, rainfall, accumulation, T_mean, mp) -> R [kg m-2 yr-1]

Annual refreeze, limited by both the available liquid water and the cold content
of one annual accumulation layer:

    R = min(melt + rainfall, accumulation·(h(273.15) − h(T̄)) / LF)

The second term is the standard Pfeffer-style retention capacity: the energy
needed to warm one year's accumulation to the melt point, expressed as a mass of
refrozen water. Under `:constant` the enthalpy difference is `c_p·(273.15 − T̄)`,
the reference's form. A temperate column (`T̄ ≥ 273.15`) has no cold content and
refreezes nothing.
"""
@inline function _cold_content_refreeze(melt::Real, rainfall::Real,
    accumulation::Real, T_mean::Real, mp::ModelParameters)
    available = Float64(melt) + Float64(rainfall)
    capacity = if mp.heat_capacity_method === :constant
        # Grouped as the reference groups it, so the `:constant` path is bit-identical.
        mp.heat_capacity_ice * max(CtoK - Float64(T_mean), 0.0) * Float64(accumulation) / LF
    else
        cold_content_mass(mp, min(Float64(T_mean), CtoK), Float64(accumulation))
    end
    return min(available, capacity)
end

"""
    _seb_annual_melt(T_air, wind, pressure, sw, lw, vapor, albedo, dt, per_year,
                     zT_obs, zW_obs, mp) -> (melt [kg m-2 yr-1], T_surface_mean [K])

Annual melt from a zero-layer surface energy balance over the forcing series, and the mean
skin temperature of the same balance.

For each step the balance is first evaluated at the melting point. The balance decreases
monotonically with skin temperature, so a positive flux `Q` there means the skin
temperature closing it lies above 273.15 K: the surface is pinned at `273.15 K` and `Q` is
converted to melt via `Q·Δt/LF`. Otherwise [`_seb_skin_temperature`](@ref) finds the skin
temperature below the melting point. The balance is never evaluated above the melting point,
so the latent flux sees the water curve only at a melting surface, as in the transient run.
Sublimation/condensation is deliberately ignored — it is a small term for an initial guess,
and including it would need the mass feedback the marcher resolves anyway.

The mean skin temperature is returned because it is the temperature the initialized column's
deep mean should tend to, and it costs no extra pass over the forcing. It is the mean of the
per-step skin temperature with melting steps counted at `CtoK`, for the same reason the melt
branch pins the surface — energy above the melt point is melt, not sensible heat.
"""
function _seb_annual_melt(T_air::AbstractVector{<:Real}, wind::AbstractVector{<:Real},
    pressure::AbstractVector{<:Real}, sw::AbstractVector{<:Real}, lw::AbstractVector{<:Real},
    vapor::AbstractVector{<:Real}, albedo::Real, dt::Real, per_year::Real,
    zT_obs::Real, zW_obs::Real, mp::ModelParameters)

    # Roughness interpolated between the snow and ice values `calculate_temperature`
    # uses, on the same snow-cover fraction the albedo blend implies — so a partly
    # snow-covered surface does not have to be called one or the other.
    f_snow = _snow_fraction_from_albedo(albedo, mp)
    z0 = f_snow * Z0_SNOW_DRY + (1.0 - f_snow) * Z0_ICE
    zT = z0 * mp.surface_roughness_effective_ratio
    zQ = z0 * mp.surface_roughness_effective_ratio

    # Emissivity through the same selector the run uses, so a non-`:uniform`
    # `mp.emissivity_method` is not silently initialized under a different one. The
    # surface is fresh snow at initialization, hence `RE_NEW_SNOW`.
    ε, _ = _emissivity_initialize(RE_NEW_SNOW, mp)

    melt_total = 0.0
    T_surface_total = 0.0
    # Over every series at once: this both validates that they share indices — the forcing fields of one
    # record, so they must — and keeps the loop correct for any `AbstractVector`, which the signature
    # admits so that a `DimArray` forcing column can be passed without being collected first.
    @inbounds for i in eachindex(T_air, wind, pressure, sw, lw, vapor)
        cfs = _seb_forcing_step(dt, T_air[i], pressure[i], wind[i], sw[i], lw[i],
            vapor[i], zT_obs, zW_obs)
        density_air = air_density(pressure[i], T_air[i])
        sw_net = sw[i] * (1.0 - albedo)

        # Surface cannot exceed the melt point: a positive residual there drives melt.
        Q = _seb_residual(CtoK, sw_net, lw[i], ε, density_air, z0, zT, zQ, cfs, mp)
        if Q > 0.0
            T_surface_total += CtoK
            melt_total += Q * dt / LF
        else
            T_surface_total += _seb_skin_temperature(sw_net, lw[i], ε, density_air, z0, zT,
                zQ, cfs, mp)
        end
    end

    return melt_total * per_year, T_surface_total / length(T_air)
end

"""
    _seb_residual(T_surface, sw_net, lw_in, ε, density_air, z0, zT, zQ, cfs, mp) -> Q [W m-2]

Net energy flux into the surface at skin temperature `T_surface`:

    Q = SW_net + ε·LW↓ − εσT⁴ + QH + QE

Turbulent terms come from [`turbulent_heat_flux`](@ref), with the wind floor and stable limit
of `mp`.
Positive `Q` warms (or melts) the surface.
"""
@inline function _seb_residual(T_surface::Float64, sw_net::Float64, lw_in::Float64,
    ε::Float64, density_air::Float64, z0::Float64, zT::Float64, zQ::Float64,
    cfs::ClimateForcingStep, mp::ModelParameters)
    shf, lhf, _ = turbulent_heat_flux(T_surface, density_air, z0, zT, zQ, cfs;
        min_wind_speed=mp.turbulent_wind_speed_min,
        ri_max=_stable_richardson_max(mp, cfs.wind_observation_height,
            cfs.temperature_observation_height))
    return sw_net + ε * lw_in - ε * SB * T_surface^4 + shf + lhf
end

"""
    _seb_skin_temperature(sw_net, lw_in, ε, density_air, z0, zT, zQ, cfs, mp) -> T [K]

Skin temperature closing the surface energy balance at or below the melting point, by
secant iteration on [`_seb_residual`](@ref) bracketed around the air temperature, with every
iterate held in `[T_air − 60, min(T_air + 60, CtoK)]`. Returns `CtoK` when the balance there
is still positive, i.e. when the surface would melt.

The balance is monotone decreasing in `T_surface` (both the `−εσT⁴` radiative
term and the turbulent terms oppose warming), so the iteration is well behaved. A
few iterations suffice for an initial guess.
"""
@inline function _seb_skin_temperature(sw_net::Float64, lw_in::Float64, ε::Float64,
    density_air::Float64, z0::Float64, zT::Float64, zQ::Float64,
    cfs::ClimateForcingStep, mp::ModelParameters; max_iter::Int=8, tol::Float64=1e-3)

    T_a = cfs.temperature_air
    T_max = min(T_a + 60.0, CtoK)
    T1 = min(T_a + 5.0, CtoK)
    T0 = T1 - 10.0
    f0 = _seb_residual(T0, sw_net, lw_in, ε, density_air, z0, zT, zQ, cfs, mp)
    f1 = _seb_residual(T1, sw_net, lw_in, ε, density_air, z0, zT, zQ, cfs, mp)

    for _ in 1:max_iter
        denom = f1 - f0
        abs(denom) < 1e-12 && break
        T2 = T1 - f1 * (T1 - T0) / denom
        # Keep the iterate physical; a runaway secant step is not informative.
        T2 = clamp(T2, min(T_a - 60.0, T_max), T_max)
        T0, f0 = T1, f1
        T1 = T2
        f1 = _seb_residual(T1, sw_net, lw_in, ε, density_air, z0, zT, zQ, cfs, mp)
        abs(T1 - T0) < tol && break
    end

    return T1
end

"""
    _seb_forcing_step(dt, T_air, pressure, wind, sw, lw, vapor, zT_obs, zW_obs)

Minimal [`ClimateForcingStep`](@ref) for the surface-energy-balance estimate.
Only the fields [`turbulent_heat_flux`](@ref) reads are meaningful; the
climatological-mean and time-varying-parameter slots are unused here and set to
zero.
"""
@inline function _seb_forcing_step(dt::Float64, T_air::Float64, pressure::Float64,
    wind::Float64, sw::Float64, lw::Float64, vapor::Float64,
    zT_obs::Float64, zW_obs::Float64)
    return ClimateForcingStep(; dt,
        temperature_air=T_air, pressure_air=pressure, wind_speed=wind,
        shortwave_downward=sw, longwave_downward=lw, vapor_pressure=vapor,
        temperature_air_mean=T_air, wind_speed_mean=wind,
        temperature_observation_height=zT_obs, wind_observation_height=zW_obs)
end

"""
    _synoptic_amplitude(T_air, dt) -> A [K]

Amplitude of the day-to-day swings of the air temperature series `T_air` [K], at time step `dt`
[s], about its seasonal course: `√2` times the standard deviation of its daily means about their
centred 31-day running mean (truncated at the ends of the record), the amplitude of a sinusoid
with that variance. 0 for a record shorter than a day.
"""
function _synoptic_amplitude(T_air::AbstractVector{<:Real}, dt::Real)
    n_day = max(1, round(Int, 86400.0 / dt))
    n = length(T_air) ÷ n_day
    n < 2 && return 0.0
    daily = [sum(@view T_air[(k-1)*n_day+1:k*n_day]) / n_day for k in 1:n]
    # Running sums give each centred window mean in one pass.
    c = cumsum(daily)
    half = SYNOPTIC_WINDOW_DAYS ÷ 2
    s2 = 0.0
    for k in 1:n
        lo, hi = max(1, k - half), min(n, k + half)
        m = (c[hi] - (lo > 1 ? c[lo-1] : 0.0)) / (hi - lo + 1)
        s2 += (daily[k] - m)^2
    end
    return sqrt(2.0 * s2 / n)
end
