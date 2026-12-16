# The `lower_boundary = :debris` column: seasonal snow over a debris layer over glacier ice.

using GEMB: CtoK, LF, MATERIAL_SNOW, MATERIAL_DEBRIS, MATERIAL_ICE, MATERIAL_EMPTY,
    ThermalWorkspace

isdefined(@__MODULE__, :CFM_SNOW) || include(joinpath(@__DIR__, "cfm_snow_configuration.jl"))

_debris_mp(; kw...) = GEMB.initialize_parameters(; lower_boundary=:debris,
    ground_temperature_deep=CtoK - 2, ground_albedo=0.15, kw...)

@testset "debris: grid, column and validation" begin
    # Thicknesses just past the 0.1 m boundary of the 2 cm cells, where a remainder could be a sliver.
    for h in (0.005, 0.02, 0.05, 0.1, 0.10015, 0.105, 0.1099, 0.11, 0.1101, 0.2001, 0.3, 2.0)
        dz_d, dz_i = GEMB.debris_grid(h, 10.0)
        @test sum(dz_d) ≈ h
        @test sum(dz_i) ≈ 10.0
        @test maximum(dz_d) <= 0.1 + 1e-12
        @test minimum(dz_d) >= min(h, 0.01) - 1e-12
        @test dz_i[1] == GEMB.DEBRIS_ICE_DZ_TOP
        @test all(<=(0.02 + 1e-12), dz_d[cumsum(dz_d) .<= 0.1 + 1e-12])
    end
    mp = _debris_mp(debris_thickness=0.3, debris_conductivity=1.2)
    g = GEMB.column_below_snow(mp)
    nd = count(==(MATERIAL_DEBRIS), g.material)
    @test g.material == vcat(fill(MATERIAL_DEBRIS, nd), fill(MATERIAL_ICE, length(g.dz) - nd))
    # Debris conducts at its bulk conductivity, frozen or thawed; ice as ice, or water once melted.
    @test GEMB.ground_conductivity(g, 1, 0.0, g.water_total[1]) == 1.2
    @test GEMB.ground_conductivity(g, 1, g.water_total[1], g.water_total[1]) == 1.2
    @test GEMB.ground_conductivity(g, nd + 1, 0.0, g.water_total[nd+1]) == GEMB.GROUND_CONDUCTIVITY_ICE
    # An ice cell holds its ice as frozen pore water, on a melting plateau at 273.15 K.
    W = g.water_total[nd+1]
    @test W ≈ mp.density_ice * g.dz[nd+1]
    H = GEMB.ground_enthalpy(mp, 0.0, W, CtoK, 0.5W)
    @test all(GEMB.ground_state(mp, 0.0, W, H) .≈ (CtoK, 0.5W))
    @test_throws "debris_thickness must be in" _debris_mp(debris_thickness=10.0)
    @test_throws "debris_water must be in" _debris_mp(debris_water=0.5)
    @test_throws "ground_temperature_deep, the temperature of the ice at depth" _debris_mp(
        ground_temperature_deep=275.0)
end

# Constant shortwave absorbed in the top debris cell, no exchange with the air: at steady state
# the whole flux conducts through the debris and melts the ice below at F / LF, and the debris
# carries the linear profile T(z) = 273.15 + F·(h − z)/k down to the melting node at the
# debris–ice interface.
@testset "debris: steady conduction melts ice at the analytic rate" begin
    dt = 3600.0
    h = 0.2; k = 1.0; F = 50.0
    mp = _debris_mp(debris_thickness=h, debris_conductivity=k, debris_ice_depth=2.0,
        ground_temperature_deep=CtoK, dt_divisors=GEMB.fast_divisors(Int(dt) * 10000) ./ 10000)
    g = GEMB.column_below_snow(mp)
    ng = length(g.dz)
    nd = count(==(MATERIAL_DEBRIS), g.material)
    H = [GEMB.ground_enthalpy(mp, g.C_solid[j], g.water_total[j], CtoK, 0.0) for j in 1:ng]
    T = fill(CtoK, ng); L = zeros(ng)
    cfs = ClimateForcingStep(dt=dt, temperature_air=CtoK, pressure_air=9e4, wind_speed=1.0,
        longwave_downward=0.0, vapor_pressure=100.0, temperature_observation_height=2.0,
        wind_observation_height=10.0)
    tab = GEMB._stability_table!(ThermalWorkspace(), 10.0, 2.0, 0.01, 0.001)
    sfc = GEMB._ThermalSurface(1.2, 0.0, false, 0.0, 0.0, tab)
    melt_last = 0.0
    for step in 1:24*20
        K = [GEMB.ground_conductivity(g, j, L[j], g.water_total[j]) for j in 1:ng]
        gn = GEMB._GroundNodes(copy(g.C_solid), copy(g.water_total), H, K, g.dz, CtoK, g.ice_top)
        swf = zeros(ng); swf[1] = F
        GEMB._thermal_solve_ground!(Float64[], Float64[], Float64[], Float64[], gn, swf, sfc,
            0.0, false, 1.0, cfs, mp)
        for j in 1:ng-1
            T[j], L[j] = GEMB.ground_state(mp, g.C_solid[j], g.water_total[j], H[j])
        end
        melt_last, E_added = GEMB._drain_ice_melt!(H, T, L, g, mp)
        @test E_added ≈ melt_last * GEMB.specific_enthalpy(mp, CtoK)
    end
    @test melt_last ≈ F * dt / LF rtol = 0.01
    z = cumsum(g.dz[1:nd]) .- g.dz[1:nd] ./ 2
    @test T[1:nd] ≈ CtoK .+ F .* (h .- z) ./ k rtol = 1e-5
    @test all(==(CtoK), T[nd+1:ng])
end

@testset "debris: a year of snow on debris closes mass and energy" begin
    cf = synthetic_seasonal_forcing(years=1)
    mp = _debris_mp(debris_thickness=0.2, output_frequency=:daily)
    p = initialize_profile(mp, cf)
    g = GEMB.column_below_snow(mp)
    ng = length(g.dz)
    @test parent(p[:material])[1:ng] == g.material
    @test all(==(MATERIAL_EMPTY), parent(p[:material])[ng+1:end])
    # `verbose` checks every step's mass and energy budgets and the whole-run snow budget.
    o = gemb(p, cf, mp; verbose=true)
    @test DimensionalData.metadata(o)["lower_boundary"] == "debris"
    mat = parent(o[:material]); dz = parent(o[:dz]); T = parent(o[:temperature])
    for j in axes(mat, 2)
        below = (mat[:, j] .== MATERIAL_DEBRIS) .| (mat[:, j] .== MATERIAL_ICE)
        @test dz[below, j] == g.dz
        @test T[findlast(below), j] == mp.ground_temperature_deep
        @test all(<=(CtoK), T[mat[:, j] .== MATERIAL_ICE, j])
    end
    melt_ice = parent(o[:melt_ice])
    @test sum(melt_ice) > 0
    @test all(parent(o[:melt]) .>= melt_ice)
    @test parent(o[:ice_flux]) .* mp.density_ice ≈ melt_ice
    # The glacier's mass change: the snow's change less the ice melted, which the replacing ice
    # leaves in the fluxes as precipitation, snow vapor exchange and runoff.
    swe = parent(o[:snow_water_equivalent])
    smb = parent(o[:precipitation]) .+ parent(o[:evaporation_condensation]) .-
          parent(o[:evaporation_condensation_ground]) .+ parent(o[:blowing_snow]) .-
          parent(o[:runoff])
    @test cumsum(smb)[2:end] .- cumsum(smb)[1] ≈ (swe[2:end] .- swe[1]) .- cumsum(melt_ice)[2:end] .+
          melt_ice[1] atol = 1e-6
    # Snow covers the debris in winter and melts out in summer, so both kinds of day occur.
    hs = parent(o[:snow_depth])
    @test any(==(0.0), hs) && any(>(0.1), hs)
    @test all(==(0.0), melt_ice[hs .> 0.3])
end

# Ice melt below debris of thickness h, relative to that under 5 mm, falls with h past a few
# centimetres (Østrem 1959; Nicholson & Benn 2006, J. Glaciol. 52; Reid & Brock 2010, J.
# Glaciol. 56): debris thinner than its critical thickness, under 5 cm, enhances melt through its
# low albedo, and thicker debris insulates, melt falling roughly as 1/h.
@testset "debris: melt against thickness follows the Østrem curve" begin
    cf = synthetic_seasonal_forcing(years=1)
    melt(h) = sum(parent(gemb(initialize_profile(_debris_mp(debris_thickness=h,
        output_frequency=:daily), cf), cf, _debris_mp(debris_thickness=h,
        output_frequency=:daily))[:melt_ice]))
    hs = (0.005, 0.05, 0.1, 0.2, 0.5, 1.0)
    m = map(melt, hs)
    @test issorted(m; rev=true)
    r = m ./ m[1]
    @test 0.3 < r[3] < 0.8
    @test 0.05 < r[5] < 0.3
    # Beyond 0.2 m melt falls nearly as 1/h: 2.5 times the thickness, 2 to 3 times less melt.
    @test 2.0 < m[4] / m[5] < 3.0
end
