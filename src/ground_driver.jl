# The `gemb` time loop of a `lower_boundary = :ground` column. `gemb` hands over to `_gemb_ground`
# before it builds anything of the glacier path.

# Monolevel layers of a ground run in output order: the glacier run's, then the ground-only ones.
const GROUND_MONOLEVEL_LAYERS = (:melt, :runoff, :refreeze, :evaporation_condensation,
    :shortwave_net, :longwave_net, :heat_flux_sensible, :heat_flux_latent, :heat_flux_basal,
    :albedo_broadband, :blowing_snow, :percolation_depth, :ice_slab_thickness, :ice_slab_depth,
    :temperature_air, :precipitation, :rain,
    :heat_flux_ground, :snow_depth, :snow_water_equivalent,
    :soil_temperature_005, :soil_temperature_010, :soil_temperature_020,
    :soil_temperature_050, :soil_temperature_100)
const GROUND_PROFILE_LAYERS = (RESTART_LAYERS..., :material)
# Monolevel layers a `lower_boundary = :debris` run adds, all interval sums: the melt of the ice
# below the debris [kg m-2], the ice that replaces it from below [m of ice], and the part of
# `evaporation_condensation` exchanged with the debris rather than the snow [kg m-2].
const DEBRIS_MONOLEVEL_LAYERS = (:melt_ice, :ice_flux, :evaporation_condensation_ground)

_ground_monolevel_layers(mp::ModelParameters) =
    mp.lower_boundary === :prescribed ? PRESCRIBED_MONOLEVEL_LAYERS :
    mp.lower_boundary === :debris ? (GROUND_MONOLEVEL_LAYERS..., DEBRIS_MONOLEVEL_LAYERS...) :
    GROUND_MONOLEVEL_LAYERS

"""
    _gemb_ground(profile, climate_forcing, mp, model_parameters; verbose, thermal_workspace,
                 column_workspace) -> DimStack

[`gemb`](@ref) for `lower_boundary = :ground` and `:debris`, stepping [`gemb_core_ground`](@ref).

The profile layers have the layout of `ground_column.jl`: snow cells, ground cells, empty slots,
with `material` saying which is which. Output layers:

- the glacier run's surface fluxes and mass terms, with the same meaning and interval reductions;
  `heat_flux_basal` is the flux the bottom ground cell supplies;
- `heat_flux_ground` [W m-2, positive upward, interval mean], the conductive flux from the ground
  into the snow (see [`_thermal_solve_ground!`](@ref));
- `snow_depth` [m] and `snow_water_equivalent` [kg m-2], instantaneous, of the snow alone;
- `soil_temperature_005` … `soil_temperature_100` [K], instantaneous, at 0.05, 0.1, 0.2, 0.5 and
  1.0 m below the ground surface ([`ground_soil_temperature`](@ref));
- the profile layers, `ground_snow_cells_max + ng` rows;
- under `lower_boundary = :debris`, interval sums of `melt_ice` [kg m-2], the melt of the ice
  below the debris (also counted in `melt` and `runoff`), `ice_flux` [m of ice], the ice that
  replaces it from below, and `evaporation_condensation_ground` [kg m-2], the part of
  `evaporation_condensation` exchanged with the debris, whose pore water is held fixed. The
  debris and the resolved ice keep their thickness, so the surface height changes by the snow
  depth change less the cumulative `ice_flux`, and the glacier's mass by `precipitation +
  evaporation_condensation - evaporation_condensation_ground + blowing_snow - runoff`.

`evaporation_condensation` is the vapor exchanged with the snow and the ground together; the
whole-run mass budget, checked under `verbose`, counts only the part exchanged with the snow,
since the ground's water is held fixed.
"""
function _gemb_ground(profile::DimStack, climate_forcing::ClimateForcing, mp::ModelParameters,
    model_parameters::ModelParameters; verbose::Bool, thermal_workspace::ThermalWorkspace,
    column_workspace::ColumnWorkspace)

    prescribed = mp.lower_boundary === :prescribed
    debris = mp.lower_boundary === :debris
    haskey(profile, :material) || error("gemb: lower_boundary = :$(mp.lower_boundary) needs a profile with a " *
        "`material` layer; build it with `initialize_profile(mp, cf)` under that setting")
    g = prescribed ? _no_ground(mp) : column_below_snow(mp)
    full = NamedTuple(l => Vector{Float64}(parent(profile[l])) for l in GROUND_PROFILE_LAYERS)
    length(full.dz) == ground_snow_slots(mp) + length(g.dz) || error("gemb: the profile has " *
        "$(length(full.dz)) rows; a $(prescribed ? "prescribed-base" : "ground") column of these " *
        "parameters has $(ground_snow_slots(mp) + length(g.dz))")
    snow, temperature_ground, water_ground = _ground_state_split(full, g)
    if prescribed
        T_base = parent(climate_forcing.temperature_ground)
        i_bad = findfirst(!isfinite, T_base)
        i_bad === nothing || error("gemb: lower_boundary = :prescribed needs the forcing layer " *
            "temperature_ground at every step; it is $(T_base[i_bad]) at step $(i_bad)")
    else
        abs(temperature_ground[end] - mp.ground_temperature_deep) <= T_TOLERANCE || error("gemb: " *
            "the profile's bottom ground cell is at $(temperature_ground[end]) K, but " *
            "ground_temperature_deep is $(mp.ground_temperature_deep) K")
    end

    times = Vector{DateTime}(dims(climate_forcing.temperature_air, Ti).val)
    dt_f = Float64(climate_forcing.time_step)
    out_time = _compute_output_times(times, mp.output_frequency)
    output_times = Set(out_time)
    n_out = length(out_time)
    N = length(full.dz)
    ti_dim = Ti(out_time; metadata=cf_time_attributes())
    z_dim = Z(1:N; metadata=cf_layer_index_attributes())
    layers = merge(
        NamedTuple(k => DimArray(fill(NaN, n_out), (ti_dim,)) for k in _ground_monolevel_layers(mp)),
        NamedTuple(k => DimArray(fill(NaN, N, n_out), (z_dim, ti_dim))
                   for k in GROUND_PROFILE_LAYERS))
    output = DimStack(layers; layermetadata=cf_layermetadata(layers),
        metadata=merge(GEMB_CF_GLOBAL_ATTRIBUTES,
            Dict{String,Any}("dataset" => climate_forcing.dataset,
                "latitude" => climate_forcing.latitude, "longitude" => climate_forcing.longitude,
                "elevation" => climate_forcing.elevation,
                "lower_boundary" => String(mp.lower_boundary), "density_ice" => mp.density_ice),
            _profile_provenance(profile)))

    cf = climate_forcing
    f = (cf.temperature_air, cf.pressure_air, cf.precipitation, cf.wind_speed,
        cf.shortwave_downward, cf.longwave_downward, cf.vapor_pressure, cf.black_carbon_snow,
        cf.black_carbon_ice, cf.cloud_optical_thickness, cf.solar_zenith_angle,
        cf.shortwave_downward_diffuse, cf.cloud_fraction, cf.snow_drift, cf.snowfall_fraction,
        cf.albedo_observed, cf.albedo_observed_white_sky)
    # Interval sums written at each output time; the column-specific ones are `heat_flux_ground`
    # (soil and debris), the debris terms, and the prescribed base temperature.
    sum_keys = (:melt, :runoff, :refreeze, :evaporation_condensation, :shortwave_net,
        :longwave_net, :heat_flux_sensible, :heat_flux_latent, :heat_flux_basal,
        :albedo_broadband, :blowing_snow, :temperature_air, :precipitation, :rain,
        (prescribed ? (:temperature_base,) : (:heat_flux_ground,))...,
        (debris ? DEBRIS_MONOLEVEL_LAYERS : ())...)
    sums = Dict(k => 0.0 for k in sum_keys)
    mean_layers = (:shortwave_net, :longwave_net, :heat_flux_sensible, :heat_flux_latent,
        :heat_flux_basal, :albedo_broadband, :temperature_air, :heat_flux_ground, :temperature_base)
    step_sums = (:melt, :runoff, :refreeze, :evaporation_condensation, :shortwave_net,
        :heat_flux_sensible, :heat_flux_latent, :heat_flux_basal, :albedo_broadband, :rain,
        (prescribed ? () : (:heat_flux_ground,))...)
    max_percolation = 0.0
    count = 0
    oi = 0
    run_mass_initial = column_mass(snow)
    run_in = 0.0

    for i in eachindex(times)
        cfs = ClimateForcingStep(dt_f, f[1][i], f[2][i], f[3][i], f[4][i], f[5][i], f[6][i],
            f[7][i], cf.temperature_air_mean, cf.wind_speed_mean, cf.precipitation_mean,
            cf.temperature_observation_height, cf.wind_observation_height, f[8][i], f[9][i],
            f[10][i], f[11][i], f[12][i], f[13][i], cf.accumulation_mean,
            cf.temperature_air_effective, f[14][i], f[15][i], f[16][i], f[17][i])
        if prescribed
            snow, flux = gemb_core_prescribed(snow, T_base[i], cfs, model_parameters, verbose;
                thermal_workspace, column_workspace)
            # The base is an argument of the step, not a cell: within a step it is this step's
            # prescribed value, and it changes only between steps.
            flux.temperature_base === T_base[i] || error("gemb: step $(i) ran on a base of " *
                "$(flux.temperature_base) K, not its prescribed $(T_base[i]) K")
            sums[:temperature_base] += T_base[i]
        else
            snow, temperature_ground, water_ground, flux = gemb_core_ground(snow,
                temperature_ground, water_ground, g, cfs, model_parameters, verbose;
                thermal_workspace, column_workspace)
        end

        for k in step_sums
            sums[k] += getfield(flux, k)
        end
        sums[:longwave_net] += cfs.longwave_downward - flux.longwave_upward
        sums[:blowing_snow] += flux.mass_blowing_snow
        if debris
            sums[:melt_ice] += flux.melt_ice
            sums[:ice_flux] += flux.mass_added / mp.density_ice
            sums[:evaporation_condensation_ground] += flux.evaporation_condensation_ground
        end
        sums[:temperature_air] += cfs.temperature_air
        sums[:precipitation] += cfs.precipitation
        max_percolation = max(max_percolation, flux.percolation_depth)
        count += 1
        run_in += cfs.precipitation + (flux.evaporation_condensation -
                  flux.evaporation_condensation_ground) + flux.mass_blowing_snow - flux.runoff
        prescribed || (run_in += flux.mass_added)

        if times[i] in output_times
            oi += 1
            for k in sum_keys
                parent(output[k])[oi] = k in mean_layers ? sums[k] / count : sums[k]
                sums[k] = 0.0
            end
            parent(output[:percolation_depth])[oi] = max_percolation
            parent(output[:ice_slab_thickness])[oi] = flux.ice_slab_thickness
            parent(output[:ice_slab_depth])[oi] = flux.ice_slab_depth
            parent(output[:snow_depth])[oi] = sum(snow.dz)
            parent(output[:snow_water_equivalent])[oi] = column_mass(snow)
            if !prescribed
                for (k, d) in zip((:soil_temperature_005, :soil_temperature_010,
                        :soil_temperature_020, :soil_temperature_050, :soil_temperature_100),
                        GROUND_OUTPUT_DEPTHS)
                    parent(output[k])[oi] = ground_soil_temperature(temperature_ground, g, d)
                end
            end
            col = _ground_state_vectors(mp, g, snow.temperature, snow.dz, snow.density,
                snow.water, snow.grain_radius, snow.grain_dendricity, snow.grain_sphericity,
                snow.age, snow.impurity_effective, snow.impurity_effective_retained, temperature_ground, water_ground)
            for l in GROUND_PROFILE_LAYERS
                parent(output[l])[:, oi] .= getfield(col, l)
            end
            max_percolation = 0.0
            count = 0
        end
    end

    if verbose
        residual = column_mass(snow) - run_mass_initial - run_in
        tol = max(1e-6, 1e-9 * (abs(run_in) + run_mass_initial))
        abs(residual) > tol && error("gemb: whole-run mass budget of the snow over the " *
            "$(prescribed ? "prescribed base" : "ground") does not close: residual = $(residual) kg m-2")
    end
    return output
end

"""
    ground_mean_temperature(profile) -> T [K]

Thickness-weighted mean temperature of the cells below the snow of a `lower_boundary = :ground`
or `:debris` profile (soil, or debris and ice), the quantity [`gemb_spinup_ground`](@ref)
converges.
"""
function ground_mean_temperature(profile::DimStack)
    mat = parent(profile[:material]); dz = parent(profile[:dz]); T = parent(profile[:temperature])
    s = 0.0; z = 0.0
    for i in eachindex(mat)
        mat[i] in (MATERIAL_SNOW, MATERIAL_EMPTY) && continue
        s += T[i] * dz[i]; z += dz[i]
    end
    return s / z
end

"""
    _remove_snow(profile, mp) -> profile

`profile` with its snow removed and the ground unchanged: every snow slot empty.
"""
function _remove_snow(profile::DimStack, mp::ModelParameters)
    g = column_below_snow(mp)
    full = NamedTuple(l => Vector{Float64}(parent(profile[l])) for l in GROUND_PROFILE_LAYERS)
    _, Tg, Wg = _ground_state_split(full, g)
    col = _ground_state_vectors(mp, g, Float64[], Float64[], Float64[], Float64[], Float64[],
        Float64[], Float64[], Float64[], Float64[], Float64[], Tg, Wg)
    zdim = Z(1:length(col.dz); metadata=cf_layer_index_attributes())
    layers = NamedTuple(l => DimArray(getfield(col, l), (zdim,)) for l in GROUND_PROFILE_LAYERS)
    return DimStack(layers; layermetadata=cf_layermetadata(layers; time_axis=false))
end

"""
    gemb_spinup_ground(profile, cf, mp; simulation_years_maximum=$SPINUP_SIMULATION_YEARS_MAXIMUM,
                       convergence_delta_ground_temperature=0.05, require_convergence=false,
                       remove_snow=true, verbose=false, thermal_workspace=ThermalWorkspace(),
                       column_workspace=ColumnWorkspace()) -> profile

Spin up a `lower_boundary = :ground` column by repeating `cf` until the thickness-weighted mean
temperature of the ground ([`ground_mean_temperature`](@ref)) changes by less than
`convergence_delta_ground_temperature` [K] between cycles, or `simulation_years_maximum` years
have run. [`gemb_spinup`](@ref) calls this under `:ground`.

With `remove_snow` (the default) the snow is removed at the start of every cycle, so each cycle
starts from snow-free ground. For a cycle that begins on 1 October, the start of a water year,
this is the design's "snow removed at each cycle's 1 October": at a seasonal site any snow left
then carries no information, and removing it keeps a forcing error from accumulating snow across
cycles.

The returned profile's metadata records `spinup_cycles`, `spinup_converged`,
`spinup_final_delta_ground_temperature`, the convergence tolerance, `spinup_years_per_cycle`
and `spinup_years_simulated`.
"""
function gemb_spinup_ground(profile::DimStack, cf::ClimateForcing, mp::ModelParameters;
    simulation_years_maximum::Real=SPINUP_SIMULATION_YEARS_MAXIMUM, convergence_delta_ground_temperature::Real=0.05,
    require_convergence::Bool=false, remove_snow::Bool=true, verbose::Bool=false,
    thermal_workspace::ThermalWorkspace=ThermalWorkspace(),
    column_workspace::ColumnWorkspace=ColumnWorkspace())

    years_per_cycle = _years_per_cycle(cf)
    simulation_years_maximum > 0 ||
        error("simulation_years_maximum must be positive, got $simulation_years_maximum")
    max_iterations = max(1, ceil(Int, simulation_years_maximum / years_per_cycle))
    mp_spinup = ModelParameters(;
        (field => getfield(mp, field) for field in fieldnames(ModelParameters)
         if field != :output_frequency)..., output_frequency=:last)

    current = profile
    previous = ground_mean_temperature(current)
    delta = NaN
    cycles = 0
    converged = false
    for cycle in 1:max_iterations
        cycles = cycle
        remove_snow && (current = _remove_snow(current, mp))
        out = gemb(current, cf, mp_spinup; thermal_workspace, column_workspace)
        current = gemb_profile(out)
        Tm = ground_mean_temperature(current)
        delta = abs(Tm - previous)
        previous = Tm
        verbose && @info "gemb_spinup_ground cycle $cycle" mean_ground_temperature=Tm delta
        if delta < convergence_delta_ground_temperature
            converged = true
            break
        end
    end
    if !converged
        msg = "gemb_spinup_ground did not converge in $(cycles) cycles: Δ⟨T_ground⟩ = $(delta) K"
        require_convergence && error(msg)
        @warn msg
    end
    prov = (spinup_cycles=cycles, spinup_converged=converged,
        spinup_final_delta_ground_temperature=delta,
        spinup_convergence_delta_ground_temperature=Float64(convergence_delta_ground_temperature),
        spinup_years_per_cycle=years_per_cycle, spinup_years_simulated=cycles * years_per_cycle,
        spinup_simulation_years_maximum=simulation_years_maximum)
    return rebuild(current; metadata=prov)
end
