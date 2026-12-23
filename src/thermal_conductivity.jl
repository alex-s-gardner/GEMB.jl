"""
    thermal_conductivity(temperature, density, mp::ModelParameters)

Compute thermal conductivity for snow/firn/ice based on density and temperature.

For snow/firn (density < density_ice), by `mp.thermal_conductivity_method`:

- `:Sturm` — Sturm et al. (1997): `K = 0.138 - 1.01e-3*ρ + 3.233e-6*ρ^2`
- `:Calonne` — Calonne et al. (2011): `K = 0.024 - 1.23e-4*ρ + 2.5e-6*ρ^2`
- `:Calonne2019Air` (the default) — Calonne et al. (2019) eq. 5 as published, a
  temperature-dependent sigmoid blend of a snow and a firn regime, with the
  `K_air(T)/K_air(T_ref)` factor on its snow branch (matching IMAU-FDM); see
  [`_thermal_conductivity_calonne2019`](@ref)
- `:Calonne2019` — the same equation with `K_air` pinned at its reference value (matching the
  Community Firn Model). Gives higher conductivity than `:Calonne2019Air` for cold
  low-density snow — up to ~20% at 220 K — and is identical to it at and above ρ ≈ 550 and at
  the 270.15 K reference temperature
- `:Marchenko2019` — Marchenko et al. (2019) eq. 30, a linear firn fit floored by
  `:Calonne`; see [`_thermal_conductivity_marchenko2019`](@ref)
- `:SturmCalonne2019` — the Sturm et al. (1997) seasonal-snow fit for snow and the
  `:Calonne2019` firn branch for firn, joined by the Calonne et al. (2019) logistic weight;
  see [`_thermal_conductivity_sturm_calonne2019`](@ref)
- `:SturmCalonne2019Age` — `:SturmCalonne2019` for snow younger than `mp.conductivity_firn_age`
  and, for older snow and firn, `mp.conductivity_firn_method` (`:Calonne2019` or `:Marchenko2019`),
  by the layer age; see
  [`_thermal_conductivity_by_age`](@ref). The vector methods need `age`; the scalar method has
  no age and returns the `:Calonne2019` value

For ice (density >= density_ice):
- K = 9.828 * exp(-5.7e-3 * T)

The two 2019 forms are the exception: each is continuous into ice by construction (both
return `K_ice(T)` at ρ = 917) and so is evaluated at all densities rather than
short-circuiting to the ice branch.

`:Sturm` and `:Calonne` are the two older density-only fits. The `:Calonne2019` pair and
`:Marchenko2019` are recommended over them by Vandecrux et al. (2020, RetMIP Sect. 5.1), who
attribute part of a multi-model cold bias at Summit and Dye-2 to conductivity
parameterizations; `:Calonne2019Air` is the default.

Returns vector of thermal conductivities [W m-1 K-1].

# References
- Sturm, M., Holmgren, J., König, M., and Morris, K. (1997). The thermal conductivity of
  seasonal snow. *J. Glaciol.* 43, 26-41.
- Calonne, N., Flin, F., Morin, S., Lesaffre, B., Rolland du Roscoat, S., and Geindreau, C.
  (2011). Numerical and experimental investigations of the effective thermal conductivity of
  snow. *Geophys. Res. Lett.* 38, L23501.
- Calonne, N., Milliancourt, L., Burr, A., Philip, A., Martin, C. L., Flin, F., and
  Geindreau, C. (2019). Thermal conductivity of snow, firn, and porous ice from 3-D
  image-based computations. *Geophys. Res. Lett.* 46, 13079-13089.
- Marchenko, S., Cheng, G., Lötstedt, P., Pohjola, V., Pettersson, R., van Pelt, W., and
  Reijmer, C. (2019). Thermal conductivity of firn at Lomonosovfonna, Svalbard, derived from
  subsurface temperature measurements. *The Cryosphere* 13, 1843-1859.
- Yen, Y.-C. (1981). *Review of thermal properties of snow, ice and sea ice*. CRREL Report
  81-10, U.S. Army Cold Regions Research and Engineering Laboratory. (Ice branch.)
- Reid, R. C., Prausnitz, J. M., and Sherwood, T. K. (1966). *The Properties of Gases and
  Liquids*. McGraw-Hill. (Air conductivity, `:Calonne2019Air` only.)
- Vandecrux, B., et al. (2020). The firn meltwater Retention Model Intercomparison Project
  (RetMIP). *The Cryosphere* 14, 3785-3810. Sects. 5.1 and 7.
"""
thermal_conductivity(temperature::AbstractVector, density::AbstractVector, mp::ModelParameters;
                     age::Union{Nothing,AbstractVector}=nothing) =
    thermal_conductivity!(Vector{Float64}(undef, length(density)), temperature, density, mp; age)

"""
    thermal_conductivity!(K, temperature, density, mp::ModelParameters; age=nothing) -> K

Write the per-cell conductivity of [`thermal_conductivity`](@ref) into `K`, which must be indexable over
`eachindex(density)` and may be longer than the column — the surplus tail is left untouched, and no
caller sizes anything from `K`. Every entry the loop reaches is written, so `K` may arrive holding a
previous timestep's values. `age` [d], the per-cell age of the column state, is required by
`:SturmCalonne2019Age` and ignored by every other method.
"""
function thermal_conductivity!(K::AbstractVector, temperature::AbstractVector,
                               density::AbstractVector, mp::ModelParameters;
                               age::Union{Nothing,AbstractVector}=nothing)
    method = _conductivity_code(mp.thermal_conductivity_method)
    if method == _K_STURMCALONNE2019AGE
        age === nothing && throw(ArgumentError(
            "thermal_conductivity_method = :SturmCalonne2019Age needs the layer age"))
        a = mp.conductivity_firn_age
        marchenko = mp.conductivity_firn_method === :Marchenko2019
        @inbounds for i in eachindex(density)
            K[i] = _thermal_conductivity_by_age(temperature[i], density[i], age[i], a, marchenko,
                mp.density_ice)
        end
        return K
    end
    @inbounds for i in eachindex(density)
        K[i] = _thermal_conductivity_scalar(temperature[i], density[i], mp.density_ice, method)
    end
    return K
end

"""
    thermal_conductivity(temperature::Real, density::Real, mp) -> K [W m-1 K-1]

Scalar method, for callers with a single (temperature, density) pair — the
steady-state initial guess marches one parcel and would otherwise allocate a
one-element array per step.

The vector method above loops over this one, so the branch and the calibrated
coefficients have a single definition.
"""
function thermal_conductivity(temperature::Real, density::Real, mp::ModelParameters)
    method = _conductivity_code(mp.thermal_conductivity_method)
    # A single parcel carries no age; under `:SturmCalonne2019Age` it is taken as firn.
    method == _K_STURMCALONNE2019AGE && (method = _K_CALONNE2019)
    return _thermal_conductivity_scalar(Float64(temperature), Float64(density),
        mp.density_ice, method)
end

# The method is resolved to a small integer once, outside the vector method's loop, rather
# than compared as a `Symbol` per cell. (This was a `Bool` when there were only two methods.)
const _K_STURM = 1
const _K_CALONNE = 2
const _K_CALONNE2019 = 3
const _K_MARCHENKO2019 = 4
const _K_CALONNE2019AIR = 5
const _K_STURMCALONNE2019 = 6
const _K_STURMCALONNE2019AGE = 7

@inline function _conductivity_code(method::Symbol)
    method === :Sturm && return _K_STURM
    method === :Calonne && return _K_CALONNE
    method === :Calonne2019 && return _K_CALONNE2019
    method === :Marchenko2019 && return _K_MARCHENKO2019
    method === :Calonne2019Air && return _K_CALONNE2019AIR
    method === :SturmCalonne2019 && return _K_STURMCALONNE2019
    method === :SturmCalonne2019Age && return _K_STURMCALONNE2019AGE
    error("unknown thermal_conductivity_method: $(method)")
end

"""
    _thermal_conductivity_ice(T) -> K [W m-1 K-1]

Thermal conductivity of pure ice, `9.828*exp(-5.7e-3*T)` (Yen, 1981). Used both for the
ρ >= `density_ice` branch and as the temperature scaling inside the
[`_thermal_conductivity_calonne2019`](@ref) blend.
"""
@inline _thermal_conductivity_ice(T::Real) = 9.828 * exp(-5.7e-3 * T)

"""
    _thermal_conductivity_air(T) -> K [W m-1 K-1]

Thermal conductivity of air, `a*T^1.5/(b + T)` (Reid, 1966), with coefficients
`K_AIR_REID_A`/`K_AIR_REID_B`. Read only as the ratio `K_air(T)/K_air(T_ref)` inside
[`_thermal_conductivity_calonne2019`](@ref)'s `:Calonne2019Air` form, so its absolute
calibration never enters the result — see the note there.

`T^1.5` is written `T*sqrt(T)`, which the hardware does in one instruction where the
generic `pow` takes ~15x longer — measured at 14.9 ns vs 1.0 ns per element, which was
the whole of a 3.5x slowdown on this function when the air form was added. The two agree
exactly for three quarters of the doubles in 150-320 K and differ by 1 ulp (~2e-16
relative) for the rest, twelve orders of magnitude below the fit's own accuracy.
"""
@inline _thermal_conductivity_air(T::Real) = K_AIR_REID_A * (T * sqrt(T)) / (K_AIR_REID_B + T)

# The reference-temperature denominator of the air ratio, hoisted to a `const` so the
# `sqrt` and two flops behind it are not recomputed per cell per timestep. Kept as a
# denominator rather than a precomputed reciprocal: multiplying by `1/x` rounds differently
# from dividing by `x`, and the published equation is a ratio.
const K_AIR_REF = K_AIR_REID_A * (CONDUCTIVITY_T_REF * sqrt(CONDUCTIVITY_T_REF)) /
                  (K_AIR_REID_B + CONDUCTIVITY_T_REF)

"""
    _thermal_conductivity_calonne2019(T, ρ; air_factor::Bool) -> K [W m-1 K-1]

Calonne et al. (2019) eq. 5. A logistic weight `θ` in density blends two regime-specific
fits, each rescaled by the constituent conductivities at `T` relative to their values at
the temperature the fits were calibrated at (`CONDUCTIVITY_T_REF` = 270.15 K):

    θ      = 1/(1 + exp(-2a(ρ - ρ_t))),      a = 0.02, ρ_t = 450 kg m-3
    k_snow = 0.024 - 1.23e-4ρ + 2.5e-6ρ^2   (the :Calonne 2011 fit, ρ -> 0 gives air)
    k_firn = 2.107 + 0.003618(ρ - 917)       (ρ -> 917 gives ice)
    K      = (1-θ)·(K_ice/k_i)·(K_air/k_a)·k_snow + θ·(K_ice/k_i)·k_firn

The two regimes carry different scalings because they are physically different: the firn
fit describes a connected ice skeleton and so scales with ice alone, while the snow fit
describes grains in air and scales with both constituents. The reference values are
internally consistent with that reading — `k_i = 2.107` is `_thermal_conductivity_ice`
at 270.15 K to within 1.2e-4 relative, and `k_a = 0.024` is `_thermal_conductivity_air`
there to within 6.6e-3 — so the ratios are 1 at the reference temperature by construction
and the fits return their published values.

`air_factor` selects which of the two published readings of the snow term is used:

- `true` (`:Calonne2019Air`, the default) carries `K_air(T)/K_air(T_ref)`, as eq. 5 is
  printed (p. 13,087). This matches IMAU-FDM (`firn_physics.f90`, `Thermal_Cond`). Since it
  enters only as a ratio, Reid's absolute calibration cancels and only its temperature
  *shape* matters — which is why the 0.7% gap between `K_air(T_ref)` and `k_a` is irrelevant
  here.
- `false` (`:Calonne2019`) pins `K_air` at its reference value, so the snow prefactor
  collapses to `K_ice/k_i` and the whole blend takes a single factor. This matches the
  Community Firn Model, whose `diffusion.py` hardcodes `K_air = kref_a` with a standing
  TODO to find the temperature dependence.

Air conducts more poorly as it cools, so the ratio is below 1 below the reference
temperature (0.83 at 220 K, 0.88 at 233 K, 0.94 at 253 K) and `:Calonne2019` therefore
returns a *higher* conductivity than `:Calonne2019Air` for cold snow — by up to ~20% at
220 K for ρ ≲ 300, ~10% at ρ = 450, and under 0.3% by ρ = 550 where `θ → 1` and the
air-free firn branch takes over. Against eq. 5 evaluated with the paper's own constituent
conductivities at −20 and −60 °C (p. 13,081), `:Calonne2019Air` at ρ = 200 is within 3%,
while `:Calonne2019` is 27% high at −60 °C.

Both forms are continuous into ice: at ρ = 917 the weight is 1 to within 1e-8 and
`k_firn = k_i`, so `K = K_ice(T)` to the same relative precision and no ice branch is
needed. The air factor cannot disturb this because it is weighted by `(1-θ)`.

Unlike most density constants in GEMB this uses the literal 917, not `mp.density_ice`: it is
a fitted coefficient of the published regression, not a configurable property of the column
(the same reasoning as the `:Barnola1991` note in `initialize_parameters.jl`).

Cross-checked against the Community Firn Model's `Calonne2019` conductivity in
`CFM_main/diffusion.py` and IMAU-FDM's `Thermal_Cond` in `source/firn_physics.f90`.
"""
@inline function _thermal_conductivity_calonne2019(T::Real, ρ::Real; air_factor::Bool)
    a = 0.02
    ρ_transition = 450.0
    k_i = 2.107      # reference ice conductivity of the fit [W m-1 K-1]
    θ = 1.0 / (1.0 + exp(-2.0 * a * (ρ - ρ_transition)))
    k_snow = 0.024 - 1.23e-4 * ρ + 2.5e-6 * ρ^2
    k_firn = 2.107 + 0.003618 * (ρ - 917.0)
    # `air_factor` is a compile-time constant at both call sites, so this branch is folded
    # away and neither form pays for the other's arithmetic.
    if air_factor
        k_snow *= _thermal_conductivity_air(T) / K_AIR_REF
    end
    return (_thermal_conductivity_ice(T) / k_i) * ((1.0 - θ) * k_snow + θ * k_firn)
end

"""
    _thermal_conductivity_sturm_calonne2019(T, ρ) -> K [W m-1 K-1]

The `:Calonne2019` blend with its snow branch replaced by the Sturm et al. (1997) fit:

    θ      = 1/(1 + exp(-2a(ρ - ρ_t))),      a = 0.02, ρ_t = 450 kg m-3
    k_snow = 0.023 + 0.234e-3ρ               ρ ≤ 156 kg m-3
             0.138 - 1.01e-3ρ + 3.233e-6ρ^2  ρ > 156 kg m-3   (Sturm et al., 1997)
    k_firn = 2.107 + 0.003618(ρ - 917)
    K      = (K_ice(T)/k_i)·((1-θ)·k_snow + θ·k_firn)

Sturm et al. (1997) is a regression on needle-probe measurements of seasonal snow. The two
branches and the 156 kg m-3 split are those of the Community Land Model, which uses this fit for
snow on glacier land units (`snow_thermal_cond_glc_method = 'Sturm1997'`, the CLM6 default;
`SoilTemperatureMod.F90`). `:Sturm` uses the quadratic branch at every density. Calonne et al. (2019) computed firn and porous ice
from 3-D images up to 917 kg m-3, where their snow branch is the Calonne et al. (2011) fit.
Above ρ_t the firn branch dominates, so firn and ice are as in `:Calonne2019`; below it the
Sturm branch dominates. Sturm gives a lower conductivity than the Calonne (2011) snow fit from
about 160 to 700 kg m-3 (0.25 against 0.37 W m-1 K-1 at ρ = 400) and a higher one below it
(0.046 against 0.037 at ρ = 100). The same
`K_ice(T)/k_i` scaling as `:Calonne2019` is applied to the whole blend, so the form is
continuous into ice and equals `K_ice(T)` at ρ = 917.
"""
@inline function _thermal_conductivity_sturm_calonne2019(T::Real, ρ::Real)
    a = 0.02
    ρ_transition = 450.0
    k_i = 2.107
    θ = 1.0 / (1.0 + exp(-2.0 * a * (ρ - ρ_transition)))
    k_snow = ρ <= 156.0 ? 0.023 + 0.234e-3 * ρ : 0.138 - 1.01e-3 * ρ + 3.233e-6 * ρ^2
    k_firn = 2.107 + 0.003618 * (ρ - 917.0)
    return (_thermal_conductivity_ice(T) / k_i) * ((1.0 - θ) * k_snow + θ * k_firn)
end

"""
    _thermal_conductivity_by_age(T, ρ, age, age_firn) -> K [W m-1 K-1]

`:SturmCalonne2019Age`: the conductivity of a cell chosen by its age [d] rather than its density
alone,

    w = clamp((age - age_firn + Δ)/(2Δ), 0, 1),   Δ = 30 d
    K = (1 - w)·K_SturmCalonne2019(T, ρ) + w·K_firn(T, ρ)

with `K_firn` the `:Calonne2019` form, or `:Marchenko2019` when `marchenko` is set
(`mp.conductivity_firn_method`). Marchenko et al. (2019) is an effective conductivity inferred from
firn temperature profiles, so it includes heat carried by processes other than conduction through
the ice matrix; Calonne et al. (2019) is conduction through imaged microstructure only.

Sturm et al. (1997) is a fit to needle-probe measurements of seasonal snow, the snow of one
winter; Calonne et al. (2019) computed the conductivity of polar snow, firn and porous ice from
3-D images. Snow younger than `age_firn` (one year by default) is seasonal snow, on ice or on
firn, and takes the Sturm form; snow that has survived a melt season is firn and takes the
Calonne form, at any density. The two forms differ only below about 700 kg m-3, where Sturm is
lower (0.25 against 0.36 W m-1 K-1 at ρ = 400). The weight ramps linearly over `age_firn ± Δ`, so a
cell's conductivity changes continuously as it ages.
"""
@inline function _thermal_conductivity_by_age(T_in::Real, ρ::Real, age::Real, age_firn::Real,
    marchenko::Bool=false, density_ice::Float64=917.0)
    T = min(Float64(T_in), CtoK)
    Δ = 30.0
    w = clamp((Float64(age) - age_firn + Δ) / (2Δ), 0.0, 1.0)
    w == 0.0 && return _thermal_conductivity_sturm_calonne2019(T, ρ)
    k_firn = marchenko ? _thermal_conductivity_scalar(T, ρ, density_ice, _K_MARCHENKO2019) :
             _thermal_conductivity_calonne2019(T, ρ; air_factor=false)
    w == 1.0 && return k_firn
    return (1.0 - w) * _thermal_conductivity_sturm_calonne2019(T, ρ) + w * k_firn
end

"""
    _thermal_conductivity_marchenko2019(ρ) -> K [W m-1 K-1]

Marchenko et al. (2019) eq. 30, `K = 0.301e-2ρ - 0.724`, calibrated by fitting modelled to
observed subsurface temperatures at Lomonosovfonna, Svalbard, over ρ ≈ 350–900 kg m-3. It
gives higher firn conductivity than `:Sturm` or `:Calonne`, which is the direction the
multi-model cold bias in RetMIP implies.

The fit is linear and crosses zero at ρ ≈ 241, so it cannot be used at low density. It is
floored by the `:Calonne` (2011) snow fit, which the two curves cross near ρ ≈ 321 — just
below the calibration range — so the floor takes over continuously and exactly where the
regression stops being supported by data. Temperature-independent, so the ice branch
(`_thermal_conductivity_ice`) still applies at ρ >= density_ice.
"""
@inline function _thermal_conductivity_marchenko2019(ρ::Real)
    k_marchenko = 0.301e-2 * ρ - 0.724
    k_calonne = 0.024 - 1.23e-4 * ρ + 2.5e-6 * ρ^2
    return max(k_marchenko, k_calonne)
end

@inline function _thermal_conductivity_scalar(T_in::Real, ρ::Real, density_ice::Float64,
    method::Int)
    # Held at the melting-point value above `CtoK`, where the Yen (1981) and Reid (1966) fits do
    # not apply.
    T = min(Float64(T_in), CtoK)
    # The three 2019-based forms are continuous into ice by construction, so none is
    # short-circuited to the ice branch below.
    method == _K_CALONNE2019 && return _thermal_conductivity_calonne2019(T, ρ; air_factor=false)
    method == _K_CALONNE2019AIR && return _thermal_conductivity_calonne2019(T, ρ; air_factor=true)
    method == _K_STURMCALONNE2019 && return _thermal_conductivity_sturm_calonne2019(T, ρ)

    if ρ < density_ice - D_TOLERANCE
        method == _K_STURM && return 0.138 - 1.01e-3 * ρ + 3.233e-6 * ρ^2
        method == _K_CALONNE && return 0.024 - 1.23e-4 * ρ + 2.5e-6 * ρ^2
        return _thermal_conductivity_marchenko2019(ρ)
    end
    return _thermal_conductivity_ice(T)
end

"""
    _ventilation_on_ice(dz, density, mp) -> Bool

Whether `mp.ventilation_ice_depth` [m] is positive and a cell at or above `mp.impermeable_density`
starts within that depth of the surface. 0 (the default) never stops the term this way.
"""
@inline function _ventilation_on_ice(dz, density, mp::ModelParameters)
    d = mp.ventilation_ice_depth
    d > 0.0 || return false
    z = 0.0
    for i in eachindex(dz)
        z >= d && return false
        density[i] >= mp.impermeable_density - D_TOLERANCE && return true
        z += dz[i]
    end
    return false
end

"""
    ventilation_conductivity!(K, dz, density, water, grain_radius, U10, density_air, mp) -> K

Add the wind-pumping (ventilation) enhancement of `mp.ventilation_factor` to the conductivity `K` of
the dry cells nearest the surface, in place:

    K_v(z) = α · ρ_a c_a · q(z) · λ/2π,
    q(z)   = (2π k(ρ, r) / (λ μ)) · P · e^{-2πz/λ},   P = ρ_a U₁₀² H/λ

Wind over surface relief of wavelength λ (`mp.ventilation_wavelength`) and height H sets a
pressure perturbation of amplitude P on the surface, which drives a cyclic Darcy flow of air through
the firn whose flux decays as `e^{-2πz/λ}` (Colbeck, 1989, eqs. 13-17). Averaged along the surface
the flow carries no net air, so in a column model it acts as a mixing of heat over the cell
size of the flow, λ/2π, i.e. as an additional conductivity. `α = mp.ventilation_factor` carries the
relief aspect ratio: Colbeck's eqs. 17-18 give `P ≈ 2.9 ρ_a U² H/λ`, so `α ≈ 2.9 H/λ`, which is 0.07
for large drifts (H/λ = 0.025) and 0.44 for small ripples (H/λ = 0.15). 0 (the default) switches the
term off. `k` is the permeability of Calonne et al. (2012), `3.0·r²·exp(-0.013ρ)` with `r` the grain
radius [mm → m], which falls steeply with density; `μ` the dynamic viscosity of air.

The term stops at the first cell that holds liquid water or is at or above `mp.impermeable_density`:
pores filled with water, or ice, block the flow below it. Summer melt firn needs no separate test:
its coarse grains and high density already give it almost no permeability. Nothing is ventilated where a cell at or above `impermeable_density`
starts within `mp.ventilation_ice_depth` of the surface (`_ventilation_on_ice`): snow lying on ice,
on an ablation zone or a glacier in winter, is not the open polar firn the flow requires. The flux is capped at the Darcy limit, a pore
Reynolds number `ρ_a q (2r)/μ` of 1 (Bear, 1972): coarse snow under strong wind would otherwise
give an unbounded conductivity. Only cells within 3λ/2π of the surface
(where the flux is above e⁻³ of its surface value) are visited.

References: Colbeck, S. C. (1989), Air movement in snow due to windpumping, *J. Glaciol.* 35,
209-213; Albert, M. R. and McGilvary, W. R. (1992), Thermal effects due to air flow and vapor
transport in dry snow, *J. Glaciol.* 38, 273-281; Calonne, N. et al. (2012), 3-D image-based
numerical computations of snow permeability, *The Cryosphere* 6, 939-951; Bear, J. (1972),
*Dynamics of Fluids in Porous Media*, Elsevier.
"""
function ventilation_conductivity!(K::AbstractVector, dz::AbstractVector, density::AbstractVector,
    water::AbstractVector, grain_radius::AbstractVector, U10::Real, density_air::Real,
    mp::ModelParameters)
    α = mp.ventilation_factor
    α > 0.0 || return K
    λ = mp.ventilation_wavelength
    _ventilation_on_ice(dz, density, mp) && return K
    P = density_air * U10^2          # P/α, the pressure perturbation per unit α [Pa]
    z = 0.0
    zmax = 3.0 * λ / (2π)
    for i in eachindex(dz)
        z >= zmax && break
        (water[i] > WATER_TOLERANCE || density[i] >= mp.impermeable_density - D_TOLERANCE) && break
        zc = z + dz[i] / 2
        r = grain_radius[i] * 1e-3
        k = 3.0 * r^2 * exp(-0.013 * density[i])
        # Darcy flux, capped where Darcy's law stops holding: a pore Reynolds number ρ_a q d/μ
        # above 1 (Bear, 1972), with d = 2r the grain diameter.
        q = min(α * P * k / (VISCOSITY_AIR * λ / (2π)) * exp(-2π * zc / λ), VISCOSITY_AIR / (density_air * 2r))
        K[i] += density_air * HEAT_CAPACITY_AIR * q * λ / (2π)
        z += dz[i]
    end
    return K
end
