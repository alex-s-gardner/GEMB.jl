# Every output layer of GEMB runs that exercise each lower boundary and forcing regime, serialized,
# for comparing one GEMB checkout against another field by field.
#
#   julia --project=<GEMB checkout> reference_runs.jl <GEMB checkout> <out.jls>
using GEMB, Serialization, Dates, Statistics
const R = ARGS[1]
include(joinpath(R, "test", "synthetic_seasonal_forcing.jl"))
include(joinpath(R, "test", "synthetic_maritime_forcing.jl"))
include(joinpath(R, "test", "synthetic_thin_snow_forcing.jl"))
with_base(cf, Tb) = GEMB.DD.rebuild(cf; data=merge(getfield(cf, :data), (; temperature_ground=Float64.(collect(Tb)))))
seasonal_base(cf) = [GEMB.CtoK + 3.0 * cos(2π * (dayofyear(t) - 200) / 365) for t in GEMB.dims(cf.temperature_air, GEMB.Ti)]
grab(o) = Dict(String(k) => copy(parent(o[k])) for k in keys(o))
res = Dict{String,Any}()
seasonal = synthetic_seasonal_forcing(years=2)
maritime = synthetic_maritime_forcing(years=2)
thin = synthetic_thin_snow_forcing()
for (name, cf) in (("seasonal", seasonal), ("maritime", maritime), ("thin", thin))
    # The implicit solver does not settle the wet-cell states on the maritime and thin-snow sites at
    # its default settings (v1.28.0), so it is run on the seasonal site only.
    for thermal in (name == "seasonal" ? (GEMB.ExplicitThermal(), GEMB.ImplicitThermal()) : (GEMB.ExplicitThermal(),))
        mp = GEMB.initialize_parameters(; output_frequency=:daily, thermal_solver=thermal)
        res["ice_$(name)_$(nameof(typeof(thermal)))"] = grab(GEMB.gemb(GEMB.initialize_profile(mp, cf), cf, mp))
    end
    mp = GEMB.initialize_parameters(; lower_boundary=:ground, ground_temperature_deep=276.0, ground_albedo=0.2, output_frequency=:daily)
    res["ground_$name"] = grab(GEMB.gemb(GEMB.initialize_profile(mp, cf), cf, mp))
    for h in (0.005, 0.05, 0.5)
        mp = GEMB.initialize_parameters(; lower_boundary=:debris, ground_temperature_deep=GEMB.CtoK - 2, ground_albedo=0.15,
                                        debris_thickness=h, output_frequency=:daily)
        res["debris_$(name)_$h"] = grab(GEMB.gemb(GEMB.initialize_profile(mp, cf), cf, mp))
    end
    cfb = with_base(cf, seasonal_base(cf))
    mp = GEMB.initialize_parameters(; lower_boundary=:prescribed, ground_albedo=0.2, output_frequency=:daily)
    res["prescribed_$name"] = grab(GEMB.gemb(GEMB.initialize_profile(mp, cfb), cfb, mp))
end
# A spun-up glacier column on a deep firn site, and the ground spin-up.
mp = GEMB.initialize_parameters(; output_frequency=:last)
cl = GEMB.forcing_climatology(seasonal)
res["ice_spinup"] = grab(GEMB.gemb_spinup(GEMB.initialize_profile(mp, cl), cl, mp; simulation_years_maximum=30))
mp = GEMB.initialize_parameters(; lower_boundary=:ground, ground_temperature_deep=276.0, ground_albedo=0.2, output_frequency=:last)
res["ground_spinup"] = grab(GEMB.gemb_spinup_ground(GEMB.initialize_profile(mp, seasonal), seasonal, mp))
serialize(ARGS[2], res); println(length(res), " runs written to ", ARGS[2])
