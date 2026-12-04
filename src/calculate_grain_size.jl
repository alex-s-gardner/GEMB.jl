"""
    calculate_grain_size(temperature, dz, density, water, grain_radius, grain_dendricity, grain_sphericity, cfs::ClimateForcingStep, mp::ModelParameters)

Model the evolution of effective snow grain size, dendricity, and sphericity.

Accounts for different physical processes depending on snow state:
- Dendritic Snow (fresh): Evolves based on temperature gradients and liquid water content.
- Nondendritic Dry Snow: Temperature gradient metamorphism using Marbouty (1980), or
  normal grain growth after Arthern et al. (2010), selected by `mp.grain_growth_method`.
- Wet Snow: Rapid grain growth due to liquid water using Brun (1989).

Except under `:FlannerZender2006`, `mp.grain_growth_method` governs the non-dendritic *dry*
branch only; the dendritic and wet branches, and the sphericity caps, are the same on every
other setting.

- `:Marbouty` — Marbouty (1980) everywhere. Its density factor `H` vanishes at
  `DENSITY_MARBOUTY_MAX`, so grain radius is frozen throughout the firn column below a few
  metres.
- `:Arthern` — `dr²/dt = kgr·exp(-Eg/RT)` (`GRAIN_GROWTH_KGR`, `GRAIN_GROWTH_EG`) at every
  density, dropping the temperature-gradient dependence entirely. Fitted to firn, it barely
  coarsens dry surface snow.
- `:hybrid` — Marbouty below `DENSITY_MARBOUTY_MAX`, Arthern at or above it.
  Seasonal snow keeps the temperature-gradient physics; firn grains keep growing, which
  matters because `:ArthernB` densification goes as `1/r²`.
- `:Taillandier2007` — below `DENSITY_MARBOUTY_MAX`, the SSA decay of dry snow of Taillandier
  et al. (2007), equitemperature or temperature-gradient by the cell's gradient
  ([`taillandier_ssa`](@ref)); Arthern at or above it.
- `:FlannerZender2006` (the default) — the snow aging of SNICAR in CLM5.0 ([`snicar_aging_radius`](@ref)):
  the radius of every dendritic cell and every cell below `DENSITY_MARBOUTY_MAX`, dry or wet,
  grows by the Flanner and Zender (2006) law with the parameters of the SNICAR table at the
  cell's temperature, gradient and density, plus CLM's wet growth, and is capped at
  `SNICAR_RADIUS_MAX` in place of the sphericity caps. Radius is then state of its own for
  dendritic snow too, so it is no longer diagnosed from dendricity and sphericity, here or
  where cells mix ([`independent_grain_radius`](@ref)); dendricity and sphericity still evolve
  as on every other setting, for the schemes that read them. Refrozen water enters at
  `SNICAR_RADIUS_REFROZEN` ([`snicar_refreeze!`](@ref), from [`calculate_melt`](@ref)). Cells
  at or above `DENSITY_MARBOUTY_MAX` follow Arthern as under `:hybrid`.

Under `:Marbouty` and `:hybrid` dry non-dendritic snow below 400 kg m-3 grows only where the
gradient exceeds 16 K m-1 (Marbouty's `G` is 0 below it), and at the 350 kg m-3 of GEMB's fresh
snow by at most 0.2 of the 0.09 mm d-1 of Marbouty's rate (his `H`). This follows Brun et al.
(1992) as used in Crocus (Vionnet et al., 2012, Table 1), where non-dendritic snow does not grow
at gradients up to 15 K m-1: equitemperature coarsening of non-dendritic snow is represented
only by `:Taillandier2007` and `:FlannerZender2006`.

Runs unconditionally. Metamorphism is not contingent on model configuration — grains coarsen
in a real snowpack whichever albedo scheme is selected — and `grain_radius` is read by four
schemes across three modules ([`calculate_albedo`](@ref),
[`calculate_shortwave_radiation`](@ref), `:ArthernB`/`:Crocus`/`:CrocusPure` densification in
[`calculate_density`](@ref), and the grain-radius emissivity methods in
[`calculate_temperature`](@ref)). Gating the call on `albedo_method` (as this once did, and
as the MATLAB model still does) covers only the first two, leaving the other configurations
to run with grain size frozen at the initial profile — silently. Enumerating the consumers to
skip the work costs 11% on the runs that can skip it and re-breaks silently whenever a new
consumer is added, so the work is simply always done.

Returns `(grain_radius, grain_dendricity, grain_sphericity)`. **All three are updated in
place**, and the returned `grain_radius` is the same array that was passed in — pass a copy
if the incoming values are still needed. `grain_radius` used to be returned as a fresh array;
it now shares the mutation convention of the other two, which removed the largest allocation
in the function (see the `gsz` comment below).

This is a scalar-loop implementation, numerically identical element by element to the
vectorized form it replaced but without the ~30 mask / gather / broadcast temporaries that
form allocated per call.

# References
- Brun, E., David, P., Sudul, M., and Brunot, G. (1992). A numerical model to simulate
  snow-cover stratigraphy for operational avalanche forecasting. *J. Glaciol.* 38, 13-22.
- Marbouty, D. (1980). An experimental study of temperature-gradient metamorphism.
  *J. Glaciol.* 26, 303-312.
- Brun, E. (1989). Investigation on wet-snow metamorphism in respect of liquid-water content.
  *Ann. Glaciol.* 13, 22-26.
- Taillandier, A.-S., Domine, F., Simpson, W. R., Sturm, M., and Douglas, T. A. (2007). Rate of
  decrease of the specific surface area of dry snow: isothermal and temperature gradient
  conditions. *J. Geophys. Res.* 112, F03003. (`grain_growth_method = :Taillandier2007`)
- Flanner, M. G. and Zender, C. S. (2006). Linking snowpack microphysics and albedo evolution.
  *J. Geophys. Res.* 111, D12208. (`grain_growth_method = :FlannerZender2006`)
- Flanner, M. G., Zender, C. S., Randerson, J. T., and Rasch, P. J. (2007). Present-day climate
  forcing and response from black carbon in snow. *J. Geophys. Res.* 112, D11202.
- Lawrence, D. M., et al. (2018). *Technical Description of version 5.0 of the Community Land
  Model (CLM)*, section 2.3.2.3. NCAR. Code: ESCOMP/CTSM `src/biogeophys/SnowSnicarMod.F90`,
  `SnowAge_grain`, commit e7c1b5a.
- Arthern, R. J., Vaughan, D. G., Rankin, A. M., Mulvaney, R., and Thomas, E. R. (2010).
  In situ measurements of Antarctic snow compaction compared with predictions of models.
  *J. Geophys. Res.* 115, F03011. (`grain_growth_method = :Arthern`, and the Arthern half
  of `:hybrid`.)
"""
function calculate_grain_size(temperature::Vector{Float64}, dz::Vector{Float64},
    density::Vector{Float64}, water::Vector{Float64},
    grain_radius::Vector{Float64}, grain_dendricity::Vector{Float64},
    grain_sphericity::Vector{Float64},
    cfs::ClimateForcingStep, mp::ModelParameters)

    m = length(temperature)

    # Convert dt from seconds to days
    dt_days = cfs.dt / 86400.0
    snicar = independent_grain_radius(mp)

    # Work in grain size (diameter) [mm], converting `grain_radius` in place and halving it
    # back at the end. Nothing reads the incoming radius after this doubling, and both
    # callers rebind the returned vector to the same array they passed in, so the previous
    # `similar(grain_radius)` scratch array was a copy no one needed — it was the largest
    # allocation in the function (8 bytes/cell, ~73% of the total).
    gsz = grain_radius
    @inbounds @simd for i in 1:m
        gsz[i] *= 2
    end

    # Classify cells once (fixed for the whole call, matching the vectorized
    # G/J masks that were computed from the *initial* dendricity). This cannot be
    # recomputed on the fly: the dendritic branch clamps `grain_dendricity` to 0 below, so
    # by the time the non-dendritic branches test membership the distinction is gone.
    # Deliberately a `Vector{Bool}` (1 byte/cell) rather than a `BitVector` (1 bit/cell): the
    # BitVector was measured 15x slower to fill at this column size (556 ns vs 38 ns) and
    # allocates one object *more*, since its wrapper and chunk array are separate. Masked
    # bit `setindex!` does not pay for itself against 7 bytes/cell.
    isG = Vector{Bool}(undef, m)
    anyG = false
    anyJ = false
    @inbounds for i in 1:m
        g = grain_dendricity[i] > 0 + GDN_TOLERANCE
        isG[i] = g
        anyG |= g
        anyJ |= !g
    end

    ## DENDRITIC SNOW METAMORPHISM (dendricity > 0)
    if anyG
        @inbounds for i in 1:m
            isG[i] || continue
            dTi = _grain_gradient(temperature, dz, i, m)
            wi = water[i]
            if wi <= 0 + WATER_TOLERANCE
                ex = exp(-6e3 / temperature[i])
                if dTi <= 5 + T_TOLERANCE
                    # dT < 5 degC m-1
                    A = -2e8 * ex * dt_days
                    B = 1e9 * ex * dt_days
                    grain_dendricity[i] += A
                    grain_sphericity[i] += B
                else
                    # dT >= 5 degC m-1
                    C = (-2e8 * ex * dt_days) * (dTi^0.4)
                    grain_dendricity[i] += C
                    grain_sphericity[i] += C
                end
            else
                # dendritic wet snow
                lwci = _grain_lwc(water[i], density[i], dz[i])
                D = (1 / 16) * (lwci^3) * dt_days
                grain_dendricity[i] -= D
                grain_sphericity[i] += D
            end
        end

        # dendricity and sphericity can not be > 1 or < 0 (applies to all cells)
        @inbounds for i in 1:m
            gd = grain_dendricity[i]
            if gd <= 0 + GDN_TOLERANCE
                grain_dendricity[i] = 0.0
            elseif gd >= 1 - GDN_TOLERANCE
                grain_dendricity[i] = 1.0
            end
            gs = grain_sphericity[i]
            if gs <= 0 + GDN_TOLERANCE
                grain_sphericity[i] = 0.0
            elseif gs >= 1 - GDN_TOLERANCE
                grain_sphericity[i] = 1.0
            end
        end

        # new grain size (mm) for dendritic cells, using clamped values. Under the SNICAR law
        # the radius is its own state and is aged below instead.
        @inbounds for i in 1:m
            (isG[i] && !snicar) || continue
            gd = grain_dendricity[i]
            gs = grain_sphericity[i]
            gsz[i] = max(0.1 * (gd / 0.99 + (1.0 - 1.0 * gd / 0.99) *
                        (gs / 0.99 * 3.0 + (1.0 - gs / 0.99) * 4.0)), GDN_TOLERANCE * 2)
        end
    end

    ## NONDENDRITIC SNOW (dendricity == 0)
    if anyJ
        # Wet-snow grains (class 6) sphericity evolution (Brun eq. 4 regimes)
        @inbounds for i in 1:m
            isG[i] && continue
            gs = grain_sphericity[i]
            if gs > GDN_TOLERANCE && gs < 1 - GDN_TOLERANCE
                dTi = _grain_gradient(temperature, dz, i, m)
                if dTi > 5 + T_TOLERANCE
                    F1 = (-2e8 * exp(-6e3 / temperature[i]) * dt_days) * dTi^0.4
                    grain_sphericity[i] += F1
                elseif water[i] > 0 + WATER_TOLERANCE
                    lwci = _grain_lwc(water[i], density[i], dz[i])
                    # Integer exponent: `^3` and `^3.0` agree bit-for-bit, but the float
                    # exponent compiles to a `pow` call rather than two multiplies.
                    F2 = (1.0 / 16.0) * lwci^3 * dt_days
                    grain_sphericity[i] += F2
                else
                    F3 = 1e9 * exp(-6e3 / temperature[i]) * dt_days
                    grain_sphericity[i] += F3
                end
            end
        end

        # sphericity can not be > 1 or < 0 (applies to all cells)
        @inbounds for i in 1:m
            gs = grain_sphericity[i]
            if gs <= 0 + GDN_TOLERANCE
                grain_sphericity[i] = 0.0
            elseif gs >= 1 - GDN_TOLERANCE
                grain_sphericity[i] = 1.0
            end
        end

        # Dry-snow (Marbouty 1980 / Arthern 2010) and wet-snow (Brun 1989) grain growth
        dt_seconds = cfs.dt
        method = mp.grain_growth_method
        @inbounds for i in 1:m
            (isG[i] || (snicar && density[i] < DENSITY_MARBOUTY_MAX - D_TOLERANCE)) && continue
            dTi = _grain_gradient(temperature, dz, i, m)
            if (water[i] <= 0 + WATER_TOLERANCE) ||
               ((grain_sphericity[i] <= 0 + GDN_TOLERANCE) && (dTi > 5 + T_TOLERANCE))
                # DRY SNOW METAMORPHISM
                if method === :Marbouty ||
                   (method === :hybrid && density[i] < DENSITY_MARBOUTY_MAX - D_TOLERANCE)
                    # Marbouty (1980) temperature-gradient metamorphism
                    Q = _marbouty_Q(temperature[i], density[i], dTi)
                    gsz[i] += Q * dt_days
                elseif method === :Taillandier2007 &&
                       density[i] < DENSITY_MARBOUTY_MAX - D_TOLERANCE
                    # SSA decay of dry snow, in GEMB's SSA convention, over the step in hours
                    ssa = taillandier_ssa(3 / (0.091 * (gsz[i] / 2)), temperature[i], dTi,
                                          dt_seconds / 3600)
                    gsz[i] = 2 * (3 / (0.091 * ssa))
                else
                    # Arthern et al. (2010): dr²/dt = kgr·exp(-Eg/RT), in radius, so halve
                    # the working diameter and double back.
                    r = gsz[i] / 2
                    gsz[i] = 2 * sqrt(r * r + GRAIN_GROWTH_KGR *
                                            exp(-GRAIN_GROWTH_EG / (R_GAS * temperature[i])) *
                                            dt_seconds * 1e6)
                end
            else
                # WET SNOW METAMORPHISM (Brun, 1989)
                lwci = _grain_lwc(water[i], density[i], dz[i])
                E = (1.28e-8 + mp.wet_growth_factor * 4.22e-10 * (lwci^3)) * (dt_days * 86400)   # [mm^3 s^-1]
                gsz[i] = 2 * (3 / (pi * 4) * ((4 / 3) * pi * (gsz[i] / 2)^3 + E))^(1 / 3)
            end
        end

        # grain-size caps by sphericity (Brun, 1992), applied to all cells the SNICAR law
        # does not age (it caps its own at `SNICAR_RADIUS_MAX`)
        @inbounds for i in 1:m
            (snicar && (isG[i] || density[i] < DENSITY_MARBOUTY_MAX - D_TOLERANCE)) && continue
            if abs(grain_sphericity[i] - 1) < WATER_TOLERANCE
                # spherical grains: <= 2 mm
                if gsz[i] > 2 - WATER_TOLERANCE
                    gsz[i] = 2.0
                end
            else
                # non-spherical grains: <= 5 mm
                if gsz[i] > 5 - WATER_TOLERANCE
                    gsz[i] = 5.0
                end
            end
        end
    end

    ## SNICAR SNOW AGING (CLM5.0): every dendritic cell and every cell below
    ## DENSITY_MARBOUTY_MAX, dry and wet, in µm of effective radius
    if snicar
        for i in 1:m
            (isG[i] || density[i] < DENSITY_MARBOUTY_MAX - D_TOLERANCE) || continue
            M = density[i] * dz[i]
            r = snicar_aging_radius(500 * gsz[i], temperature[i],
                _grain_gradient(temperature, dz, i, m), (M + water[i]) / dz[i],
                water[i] / (M + water[i]), cfs.dt, mp.wet_growth_factor)
            gsz[i] = r / 500
        end
    end

    # Back from diameter to effective radius, in the caller's own array.
    @inbounds @simd for i in 1:m
        gsz[i] /= 2
    end

    return gsz, grain_dendricity, grain_sphericity
end

"""
    taillandier_ssa(ssa, T, gradient, dt_hours) -> ssa_new [cm2 g-1]

Specific surface area of dry snow after `dt_hours` of metamorphism at temperature `T` [K] under a
temperature gradient `gradient` [K m-1], from Taillandier et al. (2007, p. 8):

    SSA(t) = B − A·ln(t + Δt),   Δt = exp((B − SSA0)/A),   t in hours,

with, for mean temperature `Tm` [°C] and initial SSA `SSA0`, equitemperature metamorphism (eqs.
10-13, `gradient ≤ SSA_DECAY_GRADIENT_THRESHOLD`)

    A = 0.0760·SSA0 − 1.76·(Tm − 2.96),   B = 0.629·SSA0 − 15.0·(Tm − 11.2),

and temperature-gradient metamorphism (eqs. 6-9, above it)

    A = 0.0961·SSA0 − 3.44·(Tm + 1.90),   B = 0.659·SSA0 − 27.2·(Tm − 2.03).

`SSA0` is GEMB's fresh-snow SSA, `SSA_NEW_SNOW`, and `Tm` the temperature at this step. The law is
applied to the state rather than to the time since snowfall: the elapsed time is recovered from the
current SSA, `t + Δt = exp((B − ssa)/A)`, and advanced by `dt_hours`, so at constant temperature
and regime successive steps reproduce eq. 13 or eq. 9 exactly, whatever their length, and snow that
mixing has left coarser or finer than the law's curve continues from where it is. The SSA never
falls below `SSA_DECAY_MIN`, the asymptote of depth hoar (p. 10 ¶36), and is returned unchanged at
or below it.

Taillandier et al. fitted ET decays at −19.2 to −4 °C, with extrapolation to colder snow judged
reasonable (¶40), TG decays at gradients of 31-54 K m-1, and snow of density below 180 kg m-3; they
give ET as valid to about 150 days and TG to about 100 (¶36).
"""
@inline function taillandier_ssa(ssa::Float64, T::Float64, gradient::Float64, dt_hours::Float64)
    ssa <= SSA_DECAY_MIN && return ssa
    Tm = T - CtoK
    (a, b) = gradient > SSA_DECAY_GRADIENT_THRESHOLD ? (TAILLANDIER_TG_A, TAILLANDIER_TG_B) :
             (TAILLANDIER_ET_A, TAILLANDIER_ET_B)
    A = a[1] * SSA_NEW_SNOW - a[2] * (Tm - a[3])
    B = b[1] * SSA_NEW_SNOW - b[2] * (Tm - b[3])
    return max(B - A * log(exp((B - ssa) / A) + dt_hours), SSA_DECAY_MIN)
end

"""
    _grain_gradient(temperature, dz, i, m)

Absolute temperature gradient [degC m-1] at cell `i` of a column of `m` cells,
using the same finite-difference stencil as the reference implementation. The
grid-point-center separations reduce to local `dz` combinations, so no cumulative
depth array is needed.
"""
@inline function _grain_gradient(temperature::Vector{Float64}, dz::Vector{Float64}, i::Int, m::Int)
    @inbounds begin
        if m <= 1
            return 0.0
        elseif m == 2
            denom = dz[1] / 2 + dz[2] / 2
            return abs((temperature[2] - temperature[1]) / denom)
        else
            if i == 1
                denom = dz[1] / 2 + dz[2] + dz[3] / 2
                return abs((temperature[3] - temperature[1]) / denom)
            elseif i == m
                denom = dz[m-2] / 2 + dz[m-1] + dz[m] / 2
                return abs((temperature[m] - temperature[m-2]) / denom)
            else
                denom = dz[i-1] / 2 + dz[i] + dz[i+1] / 2
                return abs((temperature[i+1] - temperature[i-1]) / denom)
            end
        end
    end
end

"""
    _grain_lwc(water, density, dz)

Liquid-water content as a mass fraction [%] for a single cell, capped at 9%
(Brun, 1989 — the upper end of the range his wet-snow growth law was fitted over).
"""
@inline function _grain_lwc(water::Float64, density::Float64, dz::Float64)
    lwc = water / (density * dz) * 100
    return lwc > (9 + WATER_TOLERANCE) ? 9.0 : lwc
end

"""
    _marbouty_Q(temperature, density, dT)

Grain-growth rate coefficient Q [mm d-1] for a single cell per Fig. 9 of
Marbouty (1980). No grain growth above `DENSITY_MARBOUTY_MAX` (H = 0).
Scalar equivalent of the reference `_Marbouty`.
"""
@inline function _marbouty_Q(temperature::Float64, density::Float64, dT::Float64)

    E = 0.09       # model time growth constant [mm d-1]
    T = temperature - 273.15   # K to C
    dTc = dT / 100.0           # degC/m to degC/cm

    ## Temperature coefficient F
    F = 0.0
    if T > -6 + T_TOLERANCE
        F = 0.7 + ((T / -6) * 0.3)
    elseif T > -22 + T_TOLERANCE
        F = 1 - ((T + 6) / -16 * 0.8)
    elseif T > -40 + T_TOLERANCE
        F = 0.2 - ((T + 22) / -18 * 0.2)
    end

    ## Density coefficient H
    # Ramps 1 → 0 over [150, DENSITY_MARBOUTY_MAX]; the span is derived from the ceiling
    # rather than restated as 250 so the two cannot drift apart.
    H = 0.0
    if density < 150 - D_TOLERANCE
        H = 1.0
    elseif density < DENSITY_MARBOUTY_MAX - D_TOLERANCE
        H = 1 - ((density - 150) / (DENSITY_MARBOUTY_MAX - 150))
    end

    ## Temperature gradient coefficient G
    G = 0.0
    if dTc >= 0.7 - T_TOLERANCE
        G = 1.0
    elseif dTc >= 0.50 - T_TOLERANCE
        G = 0.90 + (((dTc - 0.50) / 0.20) * 0.1)
    elseif dTc >= 0.40 - T_TOLERANCE
        G = 0.67 + (((dTc - 0.40) / 0.10) * 0.23)
    elseif dTc >= 0.25 - T_TOLERANCE
        G = 0.10 + (((dTc - 0.25) / 0.15) * 0.57)
    elseif dTc >= 0.16 - T_TOLERANCE
        G = ((dTc - 0.16) / 0.09) * 0.1
    end

    return F * H * G * E
end
