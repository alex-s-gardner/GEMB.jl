using GEMB
using GEMB_ClimateForcing
using Test
using Dates
using InteractiveUtils   # code_typed, for the type-stability guard in test_heat_capacity.jl
using GEMB: DimensionalData, DimArray, DimStack, Ti, Z, At, Near, dims

include("cfm_snow_configuration.jl")

@testset "GEMB.jl" begin
    @testset "Heat Capacity" begin
        include("test_heat_capacity.jl")
    end
    @testset "Thermal Conductivity" begin
        include("test_thermal_conductivity.jl")
    end
    @testset "Turbulent Heat Flux" begin
        include("test_turbulent_heat_flux.jl")
    end
    @testset "Initialize Profile" begin
        include("test_initialize_profile.jl")
    end
    @testset "Shortwave Radiation" begin
        include("test_calculate_shortwave_radiation.jl")
    end
    @testset "Temperature" begin
        include("test_calculate_temperature.jl")
    end
    @testset "Albedo" begin
        include("test_calculate_albedo.jl")
    end
    @testset "Density" begin
        include("test_calculate_density.jl")
    end
    @testset "Destructive Metamorphism" begin
        include("test_destructive_metamorphism.jl")
    end
    @testset "Crocus f2 gate" begin
        include("test_crocus_f2_gate.jl")
    end
    @testset "Accumulation" begin
        include("test_calculate_accumulation.jl")
    end
    @testset "Fresh Snow: van Kampenhout 2017" begin
        include("test_fresh_snow_vankampenhout.jl")
    end
    @testset "Fresh Snow: van Kampenhout 2017, SNOTEL temperature term" begin
        include("test_fresh_snow_snotel.jl")
    end
    @testset "Fresh Snow: constant of choice" begin
        include("test_fresh_snow_constant.jl")
    end
    @testset "Melt" begin
        include("test_calculate_melt.jl")
    end
    @testset "Grain Size" begin
        include("test_calculate_grain_size.jl")
    end
    @testset "Manage Layers" begin
        include("test_manage_layer_thickness.jl")
    end
    @testset "GEMB Core" begin
        include("test_gemb_core.jl")
    end
    @testset "GEMB Driver" begin
        include("test_gemb_driver.jl")
    end
    @testset "GEMB Spinup" begin
        include("test_gemb_spinup.jl")
    end
    @testset "Forcing Climatology" begin
        include("test_forcing_climatology.jl")
    end
    @testset "Age" begin
        include("test_age.jl")
    end
    @testset "Layer impurity loading" begin
        include("test_black_carbon.jl")
    end
    @testset "Observed-albedo update" begin
        include("test_assimilate_albedo.jl")
    end
    @testset "Ablation Regime" begin
        include("test_ablation_regime.jl")
    end
    @testset "Percolation Regime" begin
        include("test_percolation_regime.jl")
    end
    @testset "Accumulation Regime" begin
        include("test_accumulation_regime.jl")
    end
    @testset "GEMB_ClimateForcing Integration" begin
        # Verify simulate → convert → run model end-to-end
        ds = GEMB_ClimateForcing.simulate_climate_forcing("test_1", 3)
        @test ds isa DimStack
        cf = initialize_forcing(ds)
        @test cf isa GEMB.ClimateForcing
        mp = GEMB.ModelParameters()
        profile = GEMB.initialize_profile(mp, cf)
        @test length(profile.dz) > 0
    end
    @testset "Grid Utilities" begin
        include("test_grid_utilities.jl")
    end

    @testset "Horizontal Strain" begin
        include("test_horizontal_strain.jl")
    end

    @testset "Blowing Snow" begin
        include("test_blowing_snow.jl")
    end
    @testset "Redeposition: Keenan 2021" begin
        include("test_redeposition.jl")
    end
    @testset "Fresh-Snow Options: Whole Model" begin
        include("test_fresh_snow_design.jl")
    end

    @testset "Hydrology" begin
        include("test_hydrology.jl")
    end

    @testset "Ground lower boundary" begin
        include("test_ground.jl")
    end
    @testset "Debris lower boundary" begin
        include("test_debris.jl")
    end
    @testset "Prescribed lower boundary" begin
        include("test_prescribed.jl")
    end

    @testset "Synthetic Regression" begin
        # Full-model regression pins at a cold site and a maritime site
        include("test_synthetic_regression.jl")
    end
end
