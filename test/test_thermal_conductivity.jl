@testset "Sturm method snow" begin
    mp = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Sturm)
    density_snow = [300.0]
    temperature_in = [260.0]

    k_out = GEMB.thermal_conductivity(temperature_in, density_snow, mp)

    expected = 0.138 - 1.01e-3 * 300.0 + 3.233e-6 * 300.0^2
    @test k_out[1] ≈ expected atol = 1e-8
end

@testset "Calonne method snow" begin
    mp = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Calonne)
    density_snow = [300.0]
    temperature_in = [260.0]

    k_out = GEMB.thermal_conductivity(temperature_in, density_snow, mp)

    expected = 0.024 - 1.23e-4 * 300.0 + 2.5e-6 * 300.0^2
    @test k_out[1] ≈ expected atol = 1e-8
end

@testset "Calonne2019 method" begin
    mp = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Calonne2019)

    # Hand-computed from Calonne et al. (2019) eq. 5, written out independently of the
    # implementation (the same expression the Community Firn Model uses).
    function k_reference(T, ρ)
        θ = 1 / (1 + exp(-2 * 0.02 * (ρ - 450.0)))
        k_snow = 0.024 - 1.23e-4 * ρ + 2.5e-6 * ρ^2
        k_firn = 2.107 + 0.003618 * (ρ - 917.0)
        K_ice = 9.828 * exp(-5.7e-3 * T)
        return (1 - θ) * (K_ice / 2.107) * k_snow + θ * (K_ice / 2.107) * k_firn
    end

    for T in (240.0, 273.15), ρ in (200.0, 450.0, 700.0, 917.0)
        @test GEMB.thermal_conductivity(T, ρ, mp) ≈ k_reference(T, ρ) rtol = 1e-14
    end

    # Continuous into ice by construction: no ice branch, and K(917) is K_ice(T). The
    # residual is the logistic weight's distance from 1 at ρ = 917 (~3e-10 relative).
    for T in (240.0, 273.15)
        @test GEMB.thermal_conductivity(T, 917.0, mp) ≈ 9.828 * exp(-5.7e-3 * T) rtol = 1e-8
    end

    # Temperature dependence, which the 2011 fit lacks
    @test GEMB.thermal_conductivity(240.0, 500.0, mp) > GEMB.thermal_conductivity(270.0, 500.0, mp)

    # Monotone in density over the full column range
    k_profile = [GEMB.thermal_conductivity(260.0, ρ, mp) for ρ in 50.0:5.0:916.0]
    @test all(diff(k_profile) .> 0)
    @test all(k_profile .> 0)

    # Vector method agrees with the scalar method
    @test GEMB.thermal_conductivity([260.0, 250.0], [300.0, 800.0], mp) ==
          [GEMB.thermal_conductivity(260.0, 300.0, mp), GEMB.thermal_conductivity(250.0, 800.0, mp)]
end

@testset "Calonne2019Air method" begin
    mp = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Calonne2019Air)
    mp_old = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Calonne2019)

    # Independent transcription of IMAU-FDM's `Thermal_Cond` (source/firn_physics.f90), which
    # is the only one of the three reference models to carry the air-conductivity ratio. Note
    # it normalizes by the *computed* Yen value at 270.15 K where GEMB and the CFM use the
    # published literal 2.107 — a 1.15e-4 relative offset that predates this method and
    # applies equally to `:Calonne2019`, so the reference below uses GEMB's convention.
    function k_reference(T, ρ)
        θ = 1 / (1 + exp(-2 * 0.02 * (ρ - 450.0)))
        k_snow = 0.024 - 1.23e-4 * ρ + 2.5e-6 * ρ^2
        k_firn = 2.107 + 0.003618 * (ρ - 917.0)
        K_ice = 9.828 * exp(-5.7e-3 * T)
        k_air(t) = 2.334e-3 * t^1.5 / (164.54 + t)
        air_ratio = k_air(T) / k_air(270.15)
        return (1 - θ) * (K_ice / 2.107) * air_ratio * k_snow + θ * (K_ice / 2.107) * k_firn
    end

    for T in (220.0, 240.0, 273.15), ρ in (200.0, 450.0, 700.0, 917.0)
        @test GEMB.thermal_conductivity(T, ρ, mp) ≈ k_reference(T, ρ) rtol = 1e-14
    end

    # Both ratios are 1 at the fit's reference temperature, so the two 2019 forms coincide
    # there exactly — the air factor is `k_air(T_ref)/k_air(T_ref)`, not an approximation.
    for ρ in (150.0, 300.0, 450.0, 600.0, 917.0)
        @test GEMB.thermal_conductivity(GEMB.CONDUCTIVITY_T_REF, ρ, mp) ==
              GEMB.thermal_conductivity(GEMB.CONDUCTIVITY_T_REF, ρ, mp_old)
    end

    # Below the reference temperature air conducts less, so this form is strictly lower than
    # `:Calonne2019` wherever the snow branch carries weight, and equal where it does not.
    for T in (220.0, 233.15, 253.15), ρ in (150.0, 300.0, 450.0)
        @test GEMB.thermal_conductivity(T, ρ, mp) < GEMB.thermal_conductivity(T, ρ, mp_old)
    end
    # ~20% at 220 K in low-density snow, falling to under 0.3% by ρ = 550 as θ -> 1.
    @test GEMB.thermal_conductivity(220.0, 200.0, mp_old) /
          GEMB.thermal_conductivity(220.0, 200.0, mp) ≈ 1.204 rtol = 1e-3
    @test GEMB.thermal_conductivity(220.0, 550.0, mp_old) /
          GEMB.thermal_conductivity(220.0, 550.0, mp) < 1.003

    # The air factor is weighted by (1-θ), so continuity into ice is preserved.
    for T in (240.0, 273.15)
        @test GEMB.thermal_conductivity(T, 917.0, mp) ≈ 9.828 * exp(-5.7e-3 * T) rtol = 1e-8
    end

    # Positive and monotone in density across the full column range, at a cold temperature
    # where the air factor is furthest from 1.
    k_profile = [GEMB.thermal_conductivity(233.15, ρ, mp) for ρ in 50.0:5.0:916.0]
    @test all(k_profile .> 0)
    @test all(diff(k_profile) .> 0)

    # Vector method agrees with the scalar method
    @test GEMB.thermal_conductivity([260.0, 250.0], [300.0, 800.0], mp) ==
          [GEMB.thermal_conductivity(260.0, 300.0, mp), GEMB.thermal_conductivity(250.0, 800.0, mp)]

    # `:Calonne2019` is untouched by the addition: it must still equal the air-free form.
    function k_reference_noair(T, ρ)
        θ = 1 / (1 + exp(-2 * 0.02 * (ρ - 450.0)))
        k_snow = 0.024 - 1.23e-4 * ρ + 2.5e-6 * ρ^2
        k_firn = 2.107 + 0.003618 * (ρ - 917.0)
        K_ice = 9.828 * exp(-5.7e-3 * T)
        return (K_ice / 2.107) * ((1 - θ) * k_snow + θ * k_firn)
    end
    for T in (220.0, 240.0, 273.15), ρ in (200.0, 450.0, 700.0, 917.0)
        @test GEMB.thermal_conductivity(T, ρ, mp_old) == k_reference_noair(T, ρ)
    end
end

@testset "The default conductivity is Calonne et al. (2019) eq. 5 as published" begin
    @test GEMB.ModelParameters().thermal_conductivity_method === :Calonne2019Air
    @test initialize_parameters().thermal_conductivity_method === :Calonne2019Air
    mp = GEMB.ModelParameters()
    mp_noair = GEMB.ModelParameters(thermal_conductivity_method=:Calonne2019)

    # Eq. 5 (p. 13,087) in BigFloat with the paper's own constituent conductivities at the three
    # temperatures it computed (p. 13,081): k_i = 2.107, 2.330, 2.900 and k_a = 0.024, 0.023,
    # 0.019 W m-1 K-1 at -3, -20 and -60 °C; k_i^ref, k_a^ref are the -3 °C values, a = 0.02,
    # ρ_transition = 450, ρ_i = 917.
    function k_eq5(ρ, k_i, k_a)
        ρ, k_i, k_a = big.((ρ, k_i, k_a))
        k_i_ref, k_a_ref = big"2.107", big"0.024"
        θ = 1 / (1 + exp(-2 * big"0.02" * (ρ - 450)))
        k_snow = big"0.024" - big"1.23e-4" * ρ + big"2.5e-6" * ρ^2
        k_firn = big"2.107" + big"0.003618" * (ρ - 917)
        return (1 - θ) * (k_i * k_a) / (k_i_ref * k_a_ref) * k_snow + θ * (k_i / k_i_ref) * k_firn
    end
    paper = ((-3.0, "2.107", "0.024"), (-20.0, "2.330", "0.023"), (-60.0, "2.900", "0.019"))
    # GEMB's ice (Yen 1981) and air (Reid 1966) conductivities differ from the paper's tabulated
    # ones by up to 2.5% at -60 °C; within that, the default reproduces eq. 5 at every density.
    for (T_C, k_i, k_a) in paper, ρ in (100.0, 200.0, 300.0, 450.0, 600.0, 800.0)
        ref = Float64(k_eq5(ρ, parse(BigFloat, k_i), parse(BigFloat, k_a)))
        @test GEMB.thermal_conductivity(T_C + 273.15, ρ, mp) ≈ ref rtol = 0.03
    end
    # At the reference temperature the constituent ratios are 1 to within 1.2e-4.
    for ρ in (100.0, 200.0, 450.0, 800.0)
        @test GEMB.thermal_conductivity(270.15, ρ, mp) ≈ Float64(k_eq5(ρ, 2.107, 0.024)) rtol = 2e-4
    end
    # The air-free form drops eq. 5's k_a(T)/k_a^ref and is far off in cold light snow:
    # 27% high at -60 °C and ρ = 200.
    ref = Float64(k_eq5(200.0, big"2.900", big"0.019"))
    @test GEMB.thermal_conductivity(213.15, 200.0, mp_noair) / ref - 1 > 0.25
    @test abs(GEMB.thermal_conductivity(213.15, 200.0, mp) / ref - 1) < 0.03
end

@testset "Marchenko2019 method" begin
    mp = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Marchenko2019)
    k_marchenko(ρ) = 0.301e-2 * ρ - 0.724
    k_calonne(ρ) = 0.024 - 1.23e-4 * ρ + 2.5e-6 * ρ^2

    # In the calibration range (350-900) the linear fit is the larger of the two and is used
    for ρ in (400.0, 600.0, 900.0)
        @test GEMB.thermal_conductivity(260.0, ρ, mp) ≈ k_marchenko(ρ) rtol = 1e-14
    end

    # Below the ~321 crossing the Calonne floor takes over, so K never goes negative even
    # though the bare fit crosses zero at ρ ≈ 241
    for ρ in (50.0, 150.0, 240.0, 300.0)
        @test GEMB.thermal_conductivity(260.0, ρ, mp) ≈ k_calonne(ρ) rtol = 1e-14
    end
    @test k_marchenko(240.0) < 0                      # the fit alone is unphysical here
    @test GEMB.thermal_conductivity(260.0, 240.0, mp) > 0

    # Positive and monotone across the whole firn range, and continuous at the handover
    k_profile = [GEMB.thermal_conductivity(260.0, ρ, mp) for ρ in 50.0:1.0:916.0]
    @test all(k_profile .> 0)
    @test all(diff(k_profile) .> 0)
    @test maximum(abs.(diff(k_profile))) < 1e-2       # no step at the floor crossover

    # Higher than Sturm and Calonne through the firn, the direction RetMIP's cold bias implies
    mp_sturm = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Sturm)
    mp_calonne = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Calonne)
    for ρ in (500.0, 700.0, 800.0)
        @test GEMB.thermal_conductivity(260.0, ρ, mp) > GEMB.thermal_conductivity(260.0, ρ, mp_sturm)
        @test GEMB.thermal_conductivity(260.0, ρ, mp) > GEMB.thermal_conductivity(260.0, ρ, mp_calonne)
    end

    # Temperature-independent in firn, but the ice branch still applies at density_ice
    @test GEMB.thermal_conductivity(240.0, 600.0, mp) == GEMB.thermal_conductivity(270.0, 600.0, mp)
    @test GEMB.thermal_conductivity(240.0, 917.0, mp) ≈ 9.828 * exp(-5.7e-3 * 240.0) atol = 1e-8
end

@testset "Unknown conductivity method errors" begin
    # `ModelParameters` is not validated on construction, so the guard in the dispatch helper
    # is what catches a typo reaching the physics.
    mp = GEMB.ModelParameters(thermal_conductivity_method=:NotAMethod)
    @test_throws ErrorException GEMB.thermal_conductivity(260.0, 400.0, mp)
    @test_throws AssertionError GEMB.validate_parameters(mp)
    for m in (:Sturm, :Calonne, :Calonne2019, :Calonne2019Air, :Marchenko2019)
        @test GEMB.validate_parameters(GEMB.ModelParameters(thermal_conductivity_method=m)) === nothing
    end
end

@testset "Ice conductivity" begin
    mp = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Sturm)
    density_ice = [917.0]

    # Cold ice
    k_cold = GEMB.thermal_conductivity([240.0], density_ice, mp)
    expected_cold = 9.828 * exp(-5.7e-3 * 240.0)
    @test k_cold[1] ≈ expected_cold atol = 1e-8

    # Warm ice
    k_warm = GEMB.thermal_conductivity([270.0], density_ice, mp)
    expected_warm = 9.828 * exp(-5.7e-3 * 270.0)
    @test k_warm[1] ≈ expected_warm atol = 1e-8

    # Temperature dependence
    @test k_cold[1] != k_warm[1]
end

@testset "Mixed profile" begin
    mp = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Sturm)
    temperature_vec = [260.0, 250.0]
    density_vec = [400.0, 920.0]  # 400=Snow, 920=Ice

    k_vec = GEMB.thermal_conductivity(temperature_vec, density_vec, mp)

    # Expected Snow (Sturm)
    exp_snow = 0.138 - 1.01e-3 * 400.0 + 3.233e-6 * 400.0^2
    # Expected Ice
    exp_ice = 9.828 * exp(-5.7e-3 * 250.0)

    @test k_vec[1] ≈ exp_snow atol = 1e-8
    @test k_vec[2] ≈ exp_ice atol = 1e-8
end

@testset "Density threshold boundary" begin
    mp = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Sturm)
    d_vals = [917.0 - 1e-10, 917.0]
    t_val = 260.0

    k_out = GEMB.thermal_conductivity([t_val, t_val], d_vals, mp)

    # Just below threshold should be snow
    exp_snow = 0.138 - 1.01e-3 * d_vals[1] + 3.233e-6 * d_vals[1]^2
    @test k_out[1] ≈ exp_snow atol = 1e-8

    # At threshold should be ice
    exp_ice = 9.828 * exp(-5.7e-3 * t_val)
    @test k_out[2] ≈ exp_ice atol = 1e-8
end

@testset "conductivity is held at its melting-point value above it" begin
    for method in (:Sturm, :Calonne, :Calonne2019, :Marchenko2019, :Calonne2019Air), ρ in (100.0, 450.0, 917.0)
        mp = GEMB.ModelParameters(thermal_conductivity_method = method)
        k0 = GEMB.thermal_conductivity(GEMB.CtoK, ρ, mp)
        @test GEMB.thermal_conductivity(300.0, ρ, mp) == k0
        @test GEMB.thermal_conductivity(418.0, ρ, mp) == k0
    end
end

@testset "SturmCalonne2019 method" begin
    mp = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:SturmCalonne2019)
    @test GEMB.validate_parameters(mp) === nothing
    T_ref = GEMB.CONDUCTIVITY_T_REF
    θ(ρ) = 1 / (1 + exp(-0.04 * (ρ - 450)))
    sturm(ρ) = ρ <= 156 ? 0.023 + 0.234e-3 * ρ : 0.138 - 1.01e-3 * ρ + 3.233e-6 * ρ^2
    firn(ρ) = 2.107 + 0.003618 * (ρ - 917)
    scale = 9.828 * exp(-5.7e-3 * T_ref) / 2.107
    for ρ in (100.0, 156.0, 157.0, 300.0, 450.0, 600.0, 830.0)
        @test GEMB.thermal_conductivity(T_ref, ρ, mp) ≈ scale * ((1 - θ(ρ)) * sturm(ρ) + θ(ρ) * firn(ρ)) rtol = 1e-12
    end
    # Continuous into ice: K_ice(T) at the ice density, at any temperature.
    for T in (230.0, 263.15, 273.15)
        @test GEMB.thermal_conductivity(T, 917.0, mp) ≈ 9.828 * exp(-5.7e-3 * T) rtol = 1e-7
    end
    # Above the transition it is the Calonne (2019) firn branch: within 0.5 % of :Calonne2019 by 700 kg m-3.
    mc = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Calonne2019)
    @test isapprox(GEMB.thermal_conductivity(250.0, 700.0, mp), GEMB.thermal_conductivity(250.0, 700.0, mc); rtol = 5e-3)
    # In snow it is the Sturm fit: below :Calonne2019 at 400 kg m-3.
    @test GEMB.thermal_conductivity(T_ref, 400.0, mp) < GEMB.thermal_conductivity(T_ref, 400.0, mc)
    # The vector method agrees with the scalar one.
    ρs = [120.0, 350.0, 700.0, 917.0]; Ts = [250.0, 255.0, 260.0, 265.0]
    @test GEMB.thermal_conductivity(Ts, ρs, mp) ≈ [GEMB.thermal_conductivity(t, r, mp) for (t, r) in zip(Ts, ρs)]
end

@testset "SturmCalonne2019Age method" begin
    mp = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:SturmCalonne2019Age)
    @test GEMB.validate_parameters(mp) === nothing
    ms = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:SturmCalonne2019)
    mc = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Calonne2019)
    T = [250.0, 250.0, 250.0, 250.0]; ρ = [350.0, 350.0, 350.0, 350.0]
    a = mp.conductivity_firn_age
    K = GEMB.thermal_conductivity(T, ρ, mp; age=[0.0, a - 30, a + 30, 5a])
    ks = GEMB.thermal_conductivity(250.0, 350.0, ms); kc = GEMB.thermal_conductivity(250.0, 350.0, mc)
    @test K[1] == ks && K[2] == ks
    @test K[3] == kc && K[4] == kc
    # Continuous across the ramp: the midpoint is the mean of the two forms.
    @test GEMB.thermal_conductivity([250.0], [350.0], mp; age=[a])[1] ≈ (ks + kc) / 2
    # Snow (Sturm) is the less conductive of the two at polar-firn densities.
    @test ks < kc
    @test_throws "needs the layer age" GEMB.thermal_conductivity(T, ρ, mp)
    # The scalar method has no age and gives the firn value.
    @test GEMB.thermal_conductivity(250.0, 350.0, mp) == kc
    @test_throws "conductivity_firn_age must exceed 30 d" GEMB.validate_parameters(
        GEMB.ModelParameters(thermal_conductivity_method=:SturmCalonne2019Age, conductivity_firn_age=10.0))
end

@testset "SturmCalonne2019Age with the Marchenko2019 firn branch" begin
    mp = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:SturmCalonne2019Age,
        conductivity_firn_method=:Marchenko2019)
    @test GEMB.validate_parameters(mp) === nothing
    mm = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:Marchenko2019)
    ms = GEMB.ModelParameters(density_ice=917.0, thermal_conductivity_method=:SturmCalonne2019)
    a = mp.conductivity_firn_age
    K = GEMB.thermal_conductivity([250.0, 250.0], [450.0, 450.0], mp; age=[0.0, 5a])
    @test K[1] == GEMB.thermal_conductivity(250.0, 450.0, ms)
    @test K[2] == GEMB.thermal_conductivity(250.0, 450.0, mm)
    @test_throws "conductivity_firn_method must be Calonne2019 or Marchenko2019" GEMB.validate_parameters(
        GEMB.ModelParameters(thermal_conductivity_method=:SturmCalonne2019Age, conductivity_firn_method=:Sturm))
end

@testset "ventilation conductivity (wind pumping)" begin
    mp0 = GEMB.ModelParameters()
    @test mp0.ventilation_factor == 0.0
    mp = GEMB.ModelParameters(ventilation_factor=1.0, ventilation_wavelength=5.0)
    @test GEMB.validate_parameters(mp) === nothing
    dz = fill(0.25, 12); ρ = fill(350.0, 12); W = zeros(12); r = fill(0.3, 12)
    K0 = fill(0.25, 12)
    # Off: unchanged.
    @test GEMB.ventilation_conductivity!(copy(K0), dz, ρ, W, r, 10.0, 1.0, mp0) == K0
    K = GEMB.ventilation_conductivity!(copy(K0), dz, ρ, W, r, 10.0, 1.0, mp)
    ΔK = K .- K0
    # Closed form at the first cell centre.
    k = 3.0 * (0.3e-3)^2 * exp(-0.013 * 350.0)
    expected = 1.0 * 1.0 * GEMB.HEAT_CAPACITY_AIR * (1.0 * 10.0^2) / GEMB.VISCOSITY_AIR * k * exp(-2π * 0.125 / 5.0)
    @test ΔK[1] ≈ expected rtol = 1e-12
    # Coarse snow under strong wind: the flux is held at the Darcy limit ρ_a q 2r/μ = 1.
    rc = fill(1.5, 12); Kc = GEMB.ventilation_conductivity!(copy(K0), dz, fill(150.0, 12), W, rc, 25.0, 1.0, mp)
    qmax = GEMB.VISCOSITY_AIR / (1.0 * 2 * 1.5e-3)
    @test Kc[1] - K0[1] ≈ GEMB.HEAT_CAPACITY_AIR * qmax * 5.0 / (2π) rtol = 1e-12
    # α scales the pressure, hence the uncapped flux, linearly.
    mp3 = GEMB.ModelParameters(ventilation_factor=0.3, ventilation_wavelength=5.0)
    K3 = GEMB.ventilation_conductivity!(copy(K0), dz, ρ, W, r, 10.0, 1.0, mp3)
    @test K3[1] - K0[1] ≈ 0.3 * ΔK[1] rtol = 1e-12
    # Decays with depth as exp(-2π dz/λ) per cell and stops below 3λ/2π (2.39 m: 10 cells).
    @test ΔK[2] / ΔK[1] ≈ exp(-2π * 0.25 / 5.0) rtol = 1e-12
    @test all(ΔK[1:10] .> 0) && all(ΔK[11:12] .== 0)
    # Scales with U² and with the factor.
    K2 = GEMB.ventilation_conductivity!(copy(K0), dz, ρ, W, r, 5.0, 1.0, mp)
    @test (K2[1] - K0[1]) ≈ ΔK[1] / 4 rtol = 1e-12
    # Stops at wet or impermeable cells.
    Ww = copy(W); Ww[3] = 1.0
    Kw = GEMB.ventilation_conductivity!(copy(K0), dz, ρ, Ww, r, 10.0, 1.0, mp)
    @test all(Kw[1:2] .> K0[1:2]) && all(Kw[3:end] .== K0[3:end])
    ρi = copy(ρ); ρi[2] = 900.0
    Ki = GEMB.ventilation_conductivity!(copy(K0), dz, ρi, W, r, 10.0, 1.0, mp)
    @test Ki[1] > K0[1] && all(Ki[2:end] .== K0[2:end])
    @test_throws "ventilation_factor must be non-negative" GEMB.validate_parameters(GEMB.ModelParameters(ventilation_factor=-1.0))
end

@testset "ventilation: lens and snow-on-ice limits" begin
    dz = fill(0.25, 12); ρ = fill(350.0, 12); W = zeros(12); r = fill(0.3, 12); K0 = fill(0.25, 12)
    # A 650 kg m-3 lens at cell 4 blocks the flow below it under a 600 lens density.
    ρl = copy(ρ); ρl[4] = 650.0
    mpl = GEMB.ModelParameters(ventilation_factor=0.1, ventilation_lens_density=600.0)
    K = GEMB.ventilation_conductivity!(copy(K0), dz, ρl, W, r, 10.0, 1.0, mpl)
    @test all(K[1:3] .> K0[1:3]) && all(K[4:end] .== K0[4:end])
    # The default lens density (830) lets it through.
    K = GEMB.ventilation_conductivity!(copy(K0), dz, ρl, W, r, 10.0, 1.0, GEMB.ModelParameters(ventilation_factor=0.1))
    @test K[5] > K0[5]
    # Snow on ice: ice at 0.75 m, within a 1 m ice depth, switches the term off.
    ρi = copy(ρ); ρi[4:end] .= 900.0
    mpi = GEMB.ModelParameters(ventilation_factor=0.1, ventilation_ice_depth=1.0)
    @test GEMB.ventilation_conductivity!(copy(K0), dz, ρi, W, r, 10.0, 1.0, mpi) == K0
    # Ice deeper than the ice depth leaves the snow above it ventilated.
    mps = GEMB.ModelParameters(ventilation_factor=0.1, ventilation_ice_depth=0.5)
    @test GEMB.ventilation_conductivity!(copy(K0), dz, ρi, W, r, 10.0, 1.0, mps)[1] > K0[1]
    @test_throws "ventilation_ice_depth must be non-negative" GEMB.validate_parameters(GEMB.ModelParameters(ventilation_ice_depth=-1.0))
end
