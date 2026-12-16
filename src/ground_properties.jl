# Thermal properties of the soil column of `lower_boundary = :ground`.
#
# A ground cell holds mineral solids (volume fraction 1 − φ) and a fixed mass of pore water
# `W = θ·ρ_w·dz`, liquid or frozen. Its enthalpy counts the solids at `c_s·T` (0 K reference) and the
# pore water as ice below the melting point (GEMB's `specific_enthalpy`), so the pore water
# freezes on a latent plateau at 273.15 K exactly as a wet snow cell's water does in
# `_wet_cell_temperature`.

# Conductivities of ice and liquid water in the saturated-soil geometric mean [W m-1 K-1]:
# ISBA `XCONDI` (`ini_csts.F90:155`) and `XCONDWTR` (`modd_isba_par.F90:94`).
const GROUND_CONDUCTIVITY_ICE = 2.22
const GROUND_CONDUCTIVITY_WATER = 0.57
# Least degree of saturation in the Kersten number (ISBA `soil.F90:251`), which keeps log10 finite.
const GROUND_SATURATION_MIN = 0.1

# Depths of the lower faces of the ground cells [m]. Below 0.1 m these are the ISBA-DIF 20-layer
# grid (`XSOILGRID` of the Crocus reference namelist, `OPTIONS_V9_reference.nam:210`); its four
# cells above 0.1 m (0.01, 0.03, 0.06, 0.1) are two 5 cm cells here, whose centres bracket the
# 5 cm soil-temperature depth and whose heat capacity bounds the explicit sub-step. Below 10 m the
# grid continues in 2 m cells.
const GROUND_LAYER_BOTTOMS = (0.05, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0,
    4.0, 5.0, 6.5, 8.0, 10.0)
const GROUND_LAYER_DEEP_DZ = 2.0

# Depths below the ground surface of the soil-temperature outputs [m], the SNOTEL soil sensors
# (2, 4, 8, 20 and 40 in.).
const GROUND_OUTPUT_DEPTHS = (0.05, 0.1, 0.2, 0.5, 1.0)

# Material codes of the `material` profile layer of a `lower_boundary = :ground` or `:debris` column.
const MATERIAL_SNOW = 0.0     # snow, firn or ice above the ground
const MATERIAL_GROUND = 1.0   # soil
const MATERIAL_EMPTY = 2.0    # an unused snow slot: zero thickness, mass and enthalpy
const MATERIAL_DEBRIS = 3.0   # supraglacial debris (`lower_boundary = :debris`)
const MATERIAL_ICE = 4.0      # glacier ice below the debris (`lower_boundary = :debris`)

"""
    ground_grid(depth) -> dz [m]

Thicknesses of the ground cells of a soil column `depth` metres deep, surface first: the faces of
`GROUND_LAYER_BOTTOMS` above `depth`, then 2 m cells, the last cell ending at `depth`.
"""
function ground_grid(depth::Real)
    bottoms = Float64[]
    for b in GROUND_LAYER_BOTTOMS
        b < depth - D_TOLERANCE && push!(bottoms, b)
    end
    b = isempty(bottoms) ? 0.0 : bottoms[end]
    while b + GROUND_LAYER_DEEP_DZ < depth - D_TOLERANCE
        b = max(b, GROUND_LAYER_BOTTOMS[end]) + GROUND_LAYER_DEEP_DZ
        push!(bottoms, b)
    end
    push!(bottoms, Float64(depth))
    dz = diff(vcat(0.0, bottoms))
    length(dz) >= 2 || error("ground_grid: a ground column of $(depth) m has fewer than 2 cells")
    return dz
end

"""
    GroundColumn

The fixed mineral-and-ice column below the snow of a `lower_boundary = :ground` or `:debris` run,
surface first. Per cell: thickness `dz` [m], solids heat capacity per unit area
`C_solid = (1 − φ)·ρ_s·c_s·dz` [J m-2 K-1], pore-water mass `water_total` [kg m-2], solids
density `density_solid` [kg m-3], solids and dry conductivities [W m-1 K-1], degree of
saturation and porosity, and the `material` code of the cell. A soil column repeats one material
over every cell ([`ground_column`](@ref)); a debris column stacks debris over ice
([`debris_column`](@ref)). An ice cell has no solids, and its pore water is the ice itself.
`ice_top` is the first ice cell, the one at the debris–ice interface, or 0 in a column without
ice. Holds no state that changes during a run.
"""
struct GroundColumn
    dz::Vector{Float64}
    C_solid::Vector{Float64}
    water_total::Vector{Float64}
    density_solid::Vector{Float64}
    conductivity_solid::Vector{Float64}
    conductivity_dry::Vector{Float64}
    saturation::Vector{Float64}    # degree of saturation θ/φ
    porosity::Vector{Float64}
    material::Vector{Float64}
    ice_top::Int
end

"""
    ground_dry_conductivity(porosity, solid_density) -> k_dry [W m-1 K-1]

Dry-soil conductivity of Johansen (1975) in the form ISBA implements
(`thrmcondz.F90:110-111`, after Peters-Lidard et al., 1998):
`k_dry = (0.135·γ_d + 64.7)/(ρ_s − 0.947·γ_d)`, `γ_d = (1 − φ)·ρ_s` the dry bulk density.

# References
- Johansen, O. (1975). *Thermal conductivity of soils*. PhD thesis, University of Trondheim.
  (CRREL Draft Translation 637, 1977.)
- Peters-Lidard, C. D., Blackburn, E., Liang, X., and Wood, E. F. (1998). The effect of soil
  thermal conductivity parameterization on surface energy fluxes and temperatures.
  *J. Atmos. Sci.* 55, 1209-1224.
"""
@inline function ground_dry_conductivity(porosity::Real, solid_density::Real)
    γd = (1 - porosity) * solid_density
    return (0.135 * γd + 64.7) / (solid_density - 0.947 * γd)
end

"""
    ground_column(mp, dz) -> GroundColumn

The soil column of `dz` [m] under `mp`'s `ground_*` parameters: every cell the same soil.
"""
function ground_column(mp::ModelParameters, dz::AbstractVector{<:Real})
    φ = mp.ground_porosity
    θ = mp.ground_water
    dzv = Vector{Float64}(dz)
    n = length(dzv)
    C_solid = [(1 - φ) * mp.ground_solid_density * mp.ground_solid_heat_capacity * d for d in dzv]
    water_total = [θ * DENSITY_WATER * d for d in dzv]
    return GroundColumn(dzv, C_solid, water_total, fill(mp.ground_solid_density, n),
        fill(mp.ground_solid_conductivity, n),
        fill(ground_dry_conductivity(φ, mp.ground_solid_density), n), fill(θ / φ, n), fill(φ, n),
        fill(MATERIAL_GROUND, n), 0)
end

# Thickness bounds of the debris cells [m]: the top `DEBRIS_TOP_DEPTH` of the layer is resolved at
# `DEBRIS_DZ_TOP`, where the diurnal temperature wave is steepest, and the rest at `DEBRIS_DZ_DEEP`.
# The ice below starts with a `DEBRIS_ICE_DZ_TOP` cell and grows by `DEBRIS_ICE_DZ_GROWTH` per cell
# to the column bottom. The top ice cell's node is at its upper face, the debris–ice interface,
# where ice melts (see `_GroundNodes`), so the cell's thickness adds no resistance between the
# debris and the melt and can be as thick as the explicit sub-step favors.
const DEBRIS_DZ_TOP = 0.02
const DEBRIS_TOP_DEPTH = 0.1
const DEBRIS_DZ_DEEP = 0.1
const DEBRIS_ICE_DZ_TOP = 0.05
const DEBRIS_ICE_DZ_GROWTH = 1.5

# `n` equal cells filling `depth`, each at most `dz_max` thick.
_equal_cells(depth::Real, dz_max::Real) = (n = max(1, ceil(Int, depth / dz_max - D_TOLERANCE));
    fill(depth / n, n))

"""
    debris_grid(thickness, ice_depth) -> (dz_debris, dz_ice) [m]

Cell thicknesses of a debris layer `thickness` metres thick and of the `ice_depth` metres of ice
below it, surface first. The debris is `DEBRIS_DZ_TOP` cells over its top `DEBRIS_TOP_DEPTH` and
`DEBRIS_DZ_DEEP` cells below that; the ice is a `DEBRIS_ICE_DZ_TOP` cell, then cells growing by
`DEBRIS_ICE_DZ_GROWTH`, the last ending at `ice_depth`. A layer thinner than one top cell is a single cell, and
no debris cell is thinner than the smaller of the layer and half a top cell.
"""
function debris_grid(thickness::Real, ice_depth::Real)
    # Debris less than half a top cell below `DEBRIS_TOP_DEPTH` is spread over the top cells
    # instead of ending the layer as a sliver, whose stability bound would set the sub-step.
    h = Float64(thickness)
    dz_debris = if h < DEBRIS_TOP_DEPTH + DEBRIS_DZ_TOP / 2
        _equal_cells(h, DEBRIS_DZ_TOP)
    else
        vcat(_equal_cells(DEBRIS_TOP_DEPTH, DEBRIS_DZ_TOP), _equal_cells(h - DEBRIS_TOP_DEPTH, DEBRIS_DZ_DEEP))
    end
    dz_ice = [DEBRIS_ICE_DZ_TOP]
    z = DEBRIS_ICE_DZ_TOP
    d = DEBRIS_ICE_DZ_TOP
    while z < ice_depth - D_TOLERANCE
        d *= DEBRIS_ICE_DZ_GROWTH
        d = min(d, ice_depth - z)
        # A remainder thinner than half the next cell joins it, so no sliver ends the column.
        ice_depth - (z + d) < d / 2 && (d = ice_depth - z)
        push!(dz_ice, d)
        z += d
    end
    length(dz_ice) >= 2 || error("debris_grid: the ice below the debris needs at least 2 cells; " *
                                 "ice_depth = $(ice_depth) m gives $(length(dz_ice))")
    return dz_debris, dz_ice
end

"""
    debris_column(mp) -> GroundColumn

The debris-over-ice column of `lower_boundary = :debris`: `mp.debris_thickness` metres of debris
of porosity `mp.debris_porosity` holding `mp.debris_water` of pore water (volume fraction) on the
grid of [`debris_grid`](@ref), over `mp.debris_ice_depth` metres of glacier ice. A debris cell's
solids are rock of `mp.debris_solid_density` and `mp.debris_solid_heat_capacity`, so its heat
capacity and the freezing of its pore water follow [`ground_enthalpy`](@ref) as a soil cell's do;
it conducts at the fixed bulk conductivity `mp.debris_conductivity`. An
ice cell has porosity 1 and no solids: its pore water, `mp.density_ice·dz` of it, is the ice, so
[`ground_state`](@ref) puts it on a melting plateau at 273.15 K. Melt on that plateau leaves the
column (see [`gemb_core_ground`](@ref)).
"""
function debris_column(mp::ModelParameters)
    dz_d, dz_i = debris_grid(mp.debris_thickness, mp.debris_ice_depth)
    nd = length(dz_d); ni = length(dz_i)
    φ = mp.debris_porosity
    θ = mp.debris_water
    dz = vcat(dz_d, dz_i)
    C_solid = vcat([(1 - φ) * mp.debris_solid_density * mp.debris_solid_heat_capacity * d for d in dz_d],
        zeros(ni))
    water_total = vcat([θ * DENSITY_WATER * d for d in dz_d], [mp.density_ice * d for d in dz_i])
    k = mp.debris_conductivity
    return GroundColumn(dz, C_solid, water_total,
        vcat(fill(mp.debris_solid_density, nd), zeros(ni)),
        vcat(fill(k, nd), zeros(ni)),
        vcat(fill(k, nd), fill(GROUND_CONDUCTIVITY_ICE, ni)),
        vcat(fill(θ / φ, nd), ones(ni)), vcat(fill(φ, nd), ones(ni)),
        vcat(fill(MATERIAL_DEBRIS, nd), fill(MATERIAL_ICE, ni)), nd + 1)
end

"""
    column_below_snow(mp) -> GroundColumn

The fixed column below the snow of `mp.lower_boundary`: the soil of [`ground_column`](@ref) under
`:ground`, the debris over ice of [`debris_column`](@ref) under `:debris`.
"""
column_below_snow(mp::ModelParameters) = mp.lower_boundary === :debris ? debris_column(mp) :
    ground_column(mp, ground_grid(mp.ground_depth))

"""
    ground_conductivity(g, j, liquid, total) -> k [W m-1 K-1]

Conductivity of cell `j` of `g` holding `liquid` of its `total` pore water [kg m-2] unfrozen, after
Johansen (1975) as ISBA implements it (`soil.F90:236-266`):

    k     = Ke·(k_sat − k_dry) + k_dry
    k_sat = k_s^(1−φ) · k_i^(φ−u) · k_w^u,      u = (1 − f)·φ
    Ke    = (1 − f)·(log10(Sr) + 1) + f·Sr,      Sr = max(0.1, θ/φ)

with `f` the frozen fraction of the pore water, `k_s` the solids conductivity,
`k_i = 2.22` and `k_w = 0.57`. The Kersten number `Ke` is the unfrozen form `log10(Sr) + 1` of
Johansen for fine soil, blended linearly in `f` with the frozen form `Sr`, as ISBA does
("a smooth transition from thawed to frozen soils"). A cell without pore water is dry soil, and
an ice cell (porosity 1, no solids) conducts as ice, or as water once melted. A debris cell
conducts at its fixed bulk conductivity, held in `g.conductivity_dry`.

# References
- Johansen, O. (1975). *Thermal conductivity of soils*. PhD thesis, University of Trondheim.
- Peters-Lidard, C. D., et al. (1998). *J. Atmos. Sci.* 55, 1209-1224.
- ISBA-DIF in SURFEX v8 (`soil.F90`, `thrmcondz.F90`), as distributed with Crocus 3.0.2.
"""
@inline function ground_conductivity(g::GroundColumn, j::Int, liquid::Float64, total::Float64)
    g.material[j] == MATERIAL_DEBRIS && return g.conductivity_dry[j]
    # An ice cell (no solids) conducts as ice, or as water once melted.
    g.material[j] == MATERIAL_ICE && return total > 0.0 && liquid >= total ? GROUND_CONDUCTIVITY_WATER :
                                   GROUND_CONDUCTIVITY_ICE
    total > 0.0 || return g.conductivity_dry[j]
    f = clamp(1.0 - liquid / total, 0.0, 1.0)
    φ = g.porosity[j]
    u = (1.0 - f) * φ
    k_sat = g.conductivity_solid[j]^(1.0 - φ) * GROUND_CONDUCTIVITY_ICE^(φ - u) *
            GROUND_CONDUCTIVITY_WATER^u
    Sr = max(GROUND_SATURATION_MIN, g.saturation[j])
    Ke = (1.0 - f) * (log10(Sr) + 1.0) + f * Sr
    return Ke * (k_sat - g.conductivity_dry[j]) + g.conductivity_dry[j]
end

# Enthalpy bounds of the freezing plateau of a ground node of solids heat capacity `Cs`
# [J m-2 K-1] and pore water `W` [kg m-2]: all of the water frozen at the melting point (`H_lo`)
# and none of it (`H_hi = H_lo + W·LF`) [J m-2].
@inline function _ground_plateau(mp::ModelParameters, Cs::Float64, W::Float64)
    H_lo = Cs * CtoK + W * specific_enthalpy(mp, CtoK)
    return H_lo, H_lo + W * LF
end

"""
    ground_enthalpy(mp, Cs, W, T, liquid) -> H [J m-2]

Enthalpy of a ground node of solids heat capacity `Cs` [J m-2 K-1] and pore water `W` [kg m-2]
at temperature `T` [K] with `liquid` [kg m-2] of that water unfrozen: the solids at `Cs·T`; the
pore water at the ice enthalpy `h(T)` below the melting point, at `h(273.15) + LF·(liquid/W)`
per kg on the plateau, and as liquid water `h(273.15) + LF + c_w·(T − 273.15)` above it, with
`c_w` = `HEAT_CAPACITY_WATER`. `liquid` is read only at `T = 273.15 K`; elsewhere the phase
follows from `T`.

The volumetric heat capacity off the plateau is that of the design,
`(1 − φ)ρ_s c_s + θ_l ρ_w c_w + θ_i ρ_i c_i`, with `c_i` GEMB's ice heat capacity.
"""
@inline function ground_enthalpy(mp::ModelParameters, Cs::Float64, W::Float64, T::Float64,
    liquid::Float64)
    if T < CtoK
        return Cs * T + W * specific_enthalpy(mp, T)
    elseif T > CtoK
        return Cs * T + W * (specific_enthalpy_water(mp) + HEAT_CAPACITY_WATER * (T - CtoK))
    end
    H_lo, _ = _ground_plateau(mp, Cs, W)
    return H_lo + clamp(liquid, 0.0, W) * LF
end

"""
    ground_state(mp, Cs, W, H) -> (T [K], liquid [kg m-2])

Inverse of [`ground_enthalpy`](@ref): the temperature and unfrozen pore water of a ground node
with enthalpy `H`. Above the plateau the map is linear; below it, with `h = aT + (b/2)T²`
(`:CuffeyPaterson`), `Cs·T + W·h(T) = H` is solved by the cancellation-free root
`T = 2H/(B + √(B² + 2bWH))`, `B = Cs + aW`.
"""
@inline function ground_state(mp::ModelParameters, Cs::Float64, W::Float64, H::Float64)
    H_lo, H_hi = _ground_plateau(mp, Cs, W)
    if H >= H_hi
        return CtoK + (H - H_hi) / (Cs + W * HEAT_CAPACITY_WATER), W
    elseif H >= H_lo
        return CtoK, (H - H_lo) / LF
    end
    if mp.heat_capacity_method === :constant
        return H / (Cs + W * mp.heat_capacity_ice), 0.0
    end
    B = Cs + HEAT_CAPACITY_CUFFEY_A * W
    return 2 * H / (B + sqrt(B * B + 2 * HEAT_CAPACITY_CUFFEY_B * W * H)), 0.0
end

"""
    ground_heat_capacity(mp, Cs, W, T) -> C [J m-2 K-1]

Sensible heat capacity of a ground node at `T` off the plateau: the solids plus the pore water
as ice below the melting point, as liquid at or above it.
"""
@inline ground_heat_capacity(mp::ModelParameters, Cs::Float64, W::Float64, T::Float64) =
    Cs + W * (T < CtoK ? heat_capacity(mp, T) : HEAT_CAPACITY_WATER)
