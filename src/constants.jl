# Physical constants and numerical tolerances used throughout GEMB.
# Each carries its source in a comment; several have no counterpart in the MATLAB model the
# code was originally translated from.

const CtoK = 273.15        # Celsius to Kelvin conversion [K]

# Specific heat capacity of snow/firn/ice [J kg-1 K-1]. This seeds
# `ModelParameters.heat_capacity_ice` and is *not* authoritative — the model reads
# `heat_capacity(mp, T)`, which honours `mp.heat_capacity_method`. The MATLAB value 2102
# is c_p at the melting point.
const HEAT_CAPACITY_ICE_DEFAULT = 2102.0

# Cuffey and Paterson (2010) eq. 9.1: c_p(T) = a + b·T, T in kelvin.
const HEAT_CAPACITY_CUFFEY_A = 152.5
const HEAT_CAPACITY_CUFFEY_B = 7.122
# Lowest ice-matrix temperature [K] at which the thermal solve hands a wet cell to
# `calculate_melt` with its water still counted liquid; below it the solve freezes the water
# itself (`_wet_cell_handoff!`). 223.15 K (−50 °C) is the coldest temperature of Cuffey and
# Paterson (2010) Table 9.1, p. 400, the pure-ice data eq. 9.1 is a fit to. A handoff below it
# carries the cell's cold content in a matrix temperature outside that support, and a matrix
# enthalpy below −a²/(2b) has no temperature under eq. 9.1 at all.
const WET_HANDOFF_TEMPERATURE_MIN = 223.15

const HEAT_CAPACITY_AIR = 1005.0  # Specific heat capacity of air [J kg-1 K-1]
const VISCOSITY_AIR = 1.6e-5      # Dynamic viscosity of air near 250 K [Pa s]

"""
    HEAT_CAPACITY_WATER

Specific heat capacity of liquid water [J kg-1 K-1]. Carries the sensible heat of
*above-freezing* liquid entering the column — i.e. rain — via the two-argument
`specific_enthalpy_water(mp, T)`, under the `rain_heat_capacity = :water` default. Pore water
in GEMB is carried strictly at the melting point, so this does not appear in the percolation
or refreeze budgets; `heat_capacity(mp, T)` remains the ice-matrix value everywhere else.
Value from the Community Firn Model (`solver.py`, `c_liq`).
"""
const HEAT_CAPACITY_WATER = 4219.9

const LF = 0.3345e6        # Latent heat of fusion [J kg-1]
const LV = 2.495e6         # Latent heat of vaporization [J kg-1]
const LS = 2.8295e6        # Latent heat of sublimation [J kg-1]
const SB = 5.67e-8         # Stefan-Boltzmann constant [W m-2 K-4]
const GRAVITY = 9.81       # Gravitational acceleration [m s-2]
const R_GAS = 8.314        # Universal gas constant [J mol-1 K-1]
const DENSITY_WATER = 1000.0  # Density of water [kg m-3]
const VON_KARMAN = 0.4     # Von Karman constant [-]

const SECONDS_PER_YEAR = 365.25 * 86400.0  # Seconds in a (Julian) year [s]
const DAYS_PER_YEAR = SECONDS_PER_YEAR / 86400.0  # Days in a (Julian) year [d]

# Ratio of the molar masses of water vapour and dry air, `M_v/M_d = 18.0153/28.9644`. Converts
# vapour pressure to specific humidity in `specific_humidity`. SURFEX's `XRD/XRV` (0.6220);
# the value here is the same ratio at full precision.
const MOLAR_MASS_RATIO_VAPOR_AIR = 0.62198

# Year length assumed by the densification rate coefficients, in days. Deliberately 365, not
# `SECONDS_PER_YEAR / 86400` (365.25): every densification scheme's `c` is applied as
# `c / DAYS_PER_YEAR_DENSIFICATION * dt` with `dt` in days, so any scheme published with SI
# per-second coefficients must be converted against *this* value for the two to cancel.
# Changing it rescales every densification rate by 0.07%; it is also ~0.07% of the offset
# against the Community Firn Model, which uses a 365.25-day year.
const DAYS_PER_YEAR_DENSIFICATION = 365.0

# Snow/firn state values shared by the accumulation physics and the steady-state
# initial guess, so a freshly initialized column and freshly fallen snow agree.
const RE_NEW_SNOW = 0.05   # New snow effective grain radius [mm]
const GDN_NEW_SNOW = 1.0   # New snow dendricity [-]
const GSP_NEW_SNOW = 0.5   # New snow sphericity [-]
const GRAIN_DIAMETER_MAX = 5.0  # Non-spherical grain diameter cap [mm] (calculate_grain_size)
const GRAIN_RADIUS_ICE = GRAIN_DIAMETER_MAX / 2  # Grain radius of bare ice [mm]
const DENSITY_PORE_CLOSEOFF = 830.0  # Pore close-off density [kg m-3]
const ALBEDO_FIRN_MAX = 0.65  # Albedo of exposed firn at pore close-off [-] (Alexander et al., 2014)
const ALBEDO_DIFFUSE_ZENITH_ANGLE = 50.0  # Effective zenith angle of diffuse radiation [degrees] (Gardner & Sharp, 2010)
const ALBEDO_SNOW_DEPTH_THICK = 0.1  # Snow depth above which firn or ice below no longer shows in the `:BrunLefebre` albedo [m] (Lefebre et al., 2003)

# Activation energy for grain growth [J mol-1], Arthern et al. (2010). Sets the
# `exp(Eg/(R·T_mean))` grain-growth factor in the accumulation-driven densification schemes
# (`_arthern_scaled_c`, `_gsfc2020_c` in `calculate_density`). Named rather than restated at
# each site so a densification scheme's assumed grain growth cannot drift from the others'.
const GRAIN_GROWTH_EG = 42400.0
# Grain-growth rate coefficient [m2 s-1], Arthern et al. (2010): dr²/dt = kgr·exp(-Eg/RT).
# Read by `calculate_grain_size` under `grain_growth_method` `:Arthern`/`:hybrid`. SI units, so
# a conversion to the module's mm² working units is applied at that call site.
const GRAIN_GROWTH_KGR = 1.3e-7
# Density above which Marbouty's (1980) temperature-gradient growth law returns zero [kg m-3],
# i.e. the ceiling of its calibration range. Read by the `H` coefficient in `_marbouty_Q`,
# which ramps to zero across [150, this].
const DENSITY_MARBOUTY_MAX = 400.0

# Dry-snow specific-surface-area (SSA) decay of `grain_growth_method = :Taillandier2007`, in
# GEMB's SSA convention S = 3/(0.091·r) [cm2 g-1, r in mm] (Gardner and Sharp, 2010, eq. 7),
# starting from the SSA of GEMB's fresh snow.
const SSA_NEW_SNOW = 3 / (0.091 * RE_NEW_SNOW)
# Taillandier et al. (2007), p. 8: SSA(t) = B − A·ln(t + Δt) with t in hours and, for initial SSA
# S0 and mean temperature Tm [°C], A = a1·S0 − a2·(Tm − a3) and B = b1·S0 − b2·(Tm − b3).
# Equitemperature (ET) metamorphism, eqs. 10-11:
const TAILLANDIER_ET_A = (0.0760, 1.76, 2.96)
const TAILLANDIER_ET_B = (0.629, 15.0, 11.2)
# Temperature-gradient (TG) metamorphism, eqs. 6-7 (A' = 0.0961·S0 − 3.44·(Tm + 1.90)):
const TAILLANDIER_TG_A = (0.0961, 3.44, -1.90)
const TAILLANDIER_TG_B = (0.659, 27.2, 2.03)
# Gradient above which the TG law applies [K m-1]. Taillandier et al. (2007, p. 10 ¶38) place the
# ET-TG boundary between 9 and 20 K m-1; 15 K m-1 is where Brun et al. (1992) start
# temperature-gradient growth (Vionnet et al., 2012, Table 1).
const SSA_DECAY_GRADIENT_THRESHOLD = 15.0
# Floor on the decaying SSA [cm2 g-1]: the asymptote Taillandier et al. (2007, p. 10 ¶36) give for
# depth hoar under TG metamorphism (r = 0.41 mm).
const SSA_DECAY_MIN = 80.0
# Snow aging of SNICAR in CLM5.0 (`grain_growth_method = :FlannerZender2006`; see
# `snicar_aging.jl`), radii in µm. Values from SnowSnicarMod.F90 (CTSM commit e7c1b5a) and the
# CLM5.0 parameter file clm50_params.c250311.nc (snw_rds_min, snw_rds_refrz, C2_liq_Brun89,
# xdrdt = 1).
# Radius of fresh snow the aging table was fitted from, r0 of dr/dt = drdt0·(τ/(r − r0 + τ))^(1/κ)
# (snw_rds_min; 3/(917·S) for S = 60 m2 kg-1, Flanner et al., 2007, p. 4).
const SNICAR_RADIUS_FRESH = 54.526
# Largest radius of the SNICAR optics table, the upper bound on aged snow (snw_rds_max).
const SNICAR_RADIUS_MAX = 1500.0
# Radius given to refrozen liquid water (snw_rds_refrz).
const SNICAR_RADIUS_REFROZEN = 1000.0
# Wet-snow growth of Brun (1989) without its dry term, dV/dt = C2·f³ for liquid mass fraction f
# [m3 s-1] (C2_liq_Brun89; C1_liq_Brun89 = 0), and the cap on f.
const SNICAR_LIQUID_GROWTH = 4.22e-13
const SNICAR_LIQUID_FRACTION_MAX = 0.1

# Density separating the two densification stages [kg m-3]. Every scheme in
# `calculate_density` switches rate coefficients here: it is the transition from
# grain-settling-dominated to creep-dominated compaction, and all the published two-stage
# coefficient pairs (Herron & Langway, Arthern, Ligtenberg, Simonsen, GSFC) are fitted
# against this same split.
const DENSITY_STAGE_TRANSITION = 550.0

# Creep activation energy [J mol-1] of Arthern et al. (2010), in both the semi-empirical law
# (`:Arthern` and the schemes that scale it) and the Appendix B physical model (`:ArthernB`).
const ARTHERN_ACTIVATION_ENERGY = 60000.0

# Creep activation energies [J mol-1] of Medley et al. (2022) eq. 18, the `:GSFC2020` refit of
# `ARTHERN_ACTIVATION_ENERGY`, below and above `DENSITY_STAGE_TRANSITION`.
const GSFC2020_ACTIVATION_ENERGY = (59500.0, 56870.0)

"""
    CROCUS_FIRN_CALIBRATION

The default Crocus firn handoff and its calibration factors (`ModelParameters` fields
`crocus_handoff_*` and `crocus_overburden_factor`), from the firn-core calibration of the GEMB
v2.0 paper: `:Crocus` hands firn to the published `:GSFC2020` law (Medley et al., 2022) from
450 kg m-3 under the `:density` rule, with every handoff rate factor at its published value, and
the Crocus overburden compaction scaled by `crocus_overburden_factor = 0.7`. It was fitted together
with `new_snow_wind_factor = 1.75` and with wind packing off (`CROCUS_FIRN_WIND_PACKING`), so the
factors assume both. `CROCUS_PUBLISHED_HANDOFF` is the same fields at the published laws; it
differs from this set only in `crocus_overburden_factor`.
"""
const CROCUS_FIRN_CALIBRATION = (;
    crocus_handoff_density = 450.0,
    crocus_handoff_law = :GSFC2020,
    crocus_handoff_rule = :density,
    crocus_handoff_k0 = 1.0,
    crocus_handoff_k1 = 1.0,
    crocus_handoff_activation_energy_shift = 0.0,
    crocus_handoff_accumulation_exponent_scale = 1.0,
    crocus_handoff_stage_density = 550.0,
    crocus_overburden_factor = 0.7,
)

"""
    NEW_SNOW_WIND_FACTOR_CALIBRATION

The default `new_snow_wind_factor`: the published amplitude of the van Kampenhout et al. (2017)
wind term, which with `CROCUS_FIRN_CALIBRATION` scores best on the weather-station profiles, firn
cores and seasonal snow of the GEMB v2.0 paper.
"""
const NEW_SNOW_WIND_FACTOR_CALIBRATION = 1.0

"""
    CROCUS_FIRN_WIND_PACKING

The default wind packing (`ModelParameters` fields `blowing_snow_method`, `drift_fetch_length`
and `redeposition_temperature_taper`), the setting `CROCUS_FIRN_CALIBRATION` was calibrated
with: no wind packing (`blowing_snow_method = :none`). Wind enters the near-surface density
through the fresh-snow wind term instead (`new_snow_wind_factor`). `drift_fetch_length` and
`redeposition_temperature_taper` are read only under `:Keenan2021`; their values here (250 m and
the Walter et al., 2024, temperature taper) are the ones that scheme was tested with.
"""
const CROCUS_FIRN_WIND_PACKING = (;
    blowing_snow_method = :none,
    drift_fetch_length = 250.0,
    redeposition_temperature_taper = true,
)

# Reference temperature of the Calonne et al. (2019) conductivity regressions [K]. Their
# eq. 5 rescales each regime fit by the ice (and air) conductivity *relative to its value
# here*, so both ratios are 1 at this temperature and the fits return their published
# values. Deliberately not `CtoK`: this is a property of the regression, not the melting
# point, and the 3 K gap between them is not a rounding artifact.
const CONDUCTIVITY_T_REF = 270.15

# Reid (1966) thermal conductivity of air, `K = a·T^1.5/(b + T)` [W m-1 K-1]. Read only by
# `_thermal_conductivity_air`, which supplies the `K_air(T)/K_air(T_ref)` factor on the snow
# branch of `:Calonne2019Air`.
const K_AIR_REID_A = 2.334e-3
const K_AIR_REID_B = 164.54

# Fresh-snow density regression of Fausto et al. (2018), `ρ0 = a + b·(T - CtoK)`
# [kg m-3, T in K], calibrated for Greenland. Read by `fresh_snow_density` under
# `new_snow_method = :FaustoFit`. The older `:Fausto` option returns
# `DENSITY_NEW_SNOW_FAUSTO_CONSTANT`, which is this same fit evaluated at one fixed
# temperature (T ≈ 256.2 K) — see that function's docstring.
const DENSITY_NEW_SNOW_FAUSTO_A = 362.1
const DENSITY_NEW_SNOW_FAUSTO_B = 2.78
const DENSITY_NEW_SNOW_FAUSTO_CONSTANT = 315.0

# Fresh-snow density coefficients for `new_snow_method = :Pahaut` — Pahaut (1975) as
# implemented in Crocus, via Lafaysse et al. (2026) eq. 35 (their `:V12` option):
# `max(50, 109 + 6·(T_air - CtoK) + 26·√U)`, with `T_air` [K] and `U` [m s-1] both
# instantaneous. Alpine seasonal snow rather than a polar ice sheet, so much lighter than
# the Fausto coefficients above over the same temperature range. The floor is published.
const DENSITY_NEW_SNOW_PAHAUT_A = 109.0
const DENSITY_NEW_SNOW_PAHAUT_B = 6.0
const DENSITY_NEW_SNOW_PAHAUT_C = 26.0
const DENSITY_NEW_SNOW_PAHAUT_MIN = 50.0

# Range accepted for `new_snow_density`, the density of `new_snow_method = :Constant` [kg m-3]. It
# spans the deposition densities the other methods return, from the 50 kg m-3 floor of `:Pahaut`
# to `:KuipersMunneke`'s 481 at the melting point, with margin.
const NEW_SNOW_DENSITY_MIN = 50.0
const NEW_SNOW_DENSITY_MAX = 550.0

# Fresh-snow density coefficients for `new_snow_method = :vanKampenhout2017` — van
# Kampenhout et al. (2017) eqs. 2-4, p. 2587: `ρ_fs = ρ_T + ρ_W`, with `ρ_T` piecewise in
# `ΔT = T_air - CtoK` [K] and `ρ_W` a function of the 10 m wind speed [m s-1].
const DENSITY_NEW_SNOW_VK17_DT_WARM = 2.0     # ΔT above which ρ_T is constant [K]
const DENSITY_NEW_SNOW_VK17_DT_COLD = -15.0   # ΔT at or below which the cold branch applies [K]
const DENSITY_NEW_SNOW_VK17_A = 50.0          # middle branch: A + B·(ΔT + 15)^1.5 [kg m-3]
const DENSITY_NEW_SNOW_VK17_B = 1.7           # [kg m-3 K-1.5]
# Temperature term of `new_snow_method = :vanKampenhout2017SNOTEL`:
# A + B·(clamp(ΔT, DT_FLOOR, DT_WARM) − DT_REF)^1.5. See `snotel_density_temperature`.
const DENSITY_NEW_SNOW_SNOTEL_A = 56.0         # [kg m-3]
const DENSITY_NEW_SNOW_SNOTEL_B = 0.85         # [kg m-3 K-1.5]
const DENSITY_NEW_SNOW_SNOTEL_DT_REF = -15.0   # reference ΔT of the power law [K]
const DENSITY_NEW_SNOW_SNOTEL_DT_FLOOR = -8.0  # ΔT at or below which ρ_T is constant [K]
const DENSITY_NEW_SNOW_SNOTEL_DT_WARM = 2.0    # ΔT above which ρ_T is constant [K]
const DENSITY_NEW_SNOW_VK17_C1 = -3.8328      # cold branch: C1·ΔT + C2·ΔT² [kg m-3 K-1]
const DENSITY_NEW_SNOW_VK17_C2 = -0.0333      # [kg m-3 K-2]
const DENSITY_NEW_SNOW_VK17_W = 266.861       # wind term: W·(½(1 + tanh(U/U_s)))^n [kg m-3]
const DENSITY_NEW_SNOW_VK17_U_SCALE = 5.0     # U_s [m s-1]
const DENSITY_NEW_SNOW_VK17_W_EXPONENT = 8.8  # n [-]
# Destructive-metamorphism settling of fresh snow, Anderson (1976) in the form of van
# Kampenhout et al. (2017) eq. 5, p. 2587, with the density taper of Schneider et al. (2022)
# eq. 3, p. 3: strain rate `c3·c2·c1·exp(-c4·(T_frz - T))`, `c1 = exp(-c5·(ρ - ρ_dm))` above
# `ρ_dm`. Read by `destructive_metamorphism_rate`.
const DESTRUCTIVE_METAMORPHISM_C3 = 2.777e-6   # [s-1], vK17 p. 2587 (Schneider: 2.78e-6)
const DESTRUCTIVE_METAMORPHISM_C4 = 0.04       # [K-1], both papers
const DESTRUCTIVE_METAMORPHISM_C5 = 0.046      # [m3 kg-1], Schneider p. 3 (46e-3)
const DESTRUCTIVE_METAMORPHISM_WET_FACTOR = 2.0  # c2 with liquid water present, vK17 p. 2587
const DESTRUCTIVE_METAMORPHISM_DENSITY_DEFAULT = 100.0  # ρ_dm [kg m-3]: CLM4 value (CLM5/vK17 p. 2587: 175)

# Walter et al. (2024) eq. 6, p. 3646: the wind-tunnel densification rate of drifting snow,
# φ(Ta) = φ₀ + A·exp(−B/(k_B·Ta)), with φ₀ = 3.5 h-1 its value below −5 °C. Used divided by φ₀,
# as the fraction of the cold-air rate.
const REDEPOSIT_TAPER_RATE_COLD = 3.5          # φ₀ [h-1]
const REDEPOSIT_TAPER_A = -3.12e38             # A₂ [h-1]
const REDEPOSIT_TAPER_B = 2.06                 # B₂ [eV]
const BOLTZMANN_EV = 8.617333262e-5            # k_B [eV K-1]

# Standard 10 m reference height of wind speed [m]: the height eq. 4 of van Kampenhout et al.
# (2017) and eqs. 3-4 of Keenan et al. (2021) define their wind at.
const WIND_HEIGHT_10M = 10.0

# Surface roughness lengths (Bougamont, 2005), shared by the transient surface
# energy balance (`calculate_temperature`) and the initial-guess one
# (`_seb_annual_melt`), which blends between the dry-snow and ice values.
const Z0_SNOW_DRY = 0.00012  # 0.12 mm, dry snow [m]
const Z0_SNOW_WET = 0.0013   # 1.3 mm, wet snow [m]
const Z0_ICE = 0.0032        # 3.2 mm, ice [m]

# Bound on the Monin-Obukhov stability parameter `ζ = z_w/L` on the unstable side, applied by
# `obukhov_stability`. Not from any of the papers cited there: it guards a numerical limit of
# the bulk formulation rather than adjusting the physics.
#
# `ζ` is diagnosed from the bulk Richardson number, which carries `wind_speed^-2`. At a
# `turbulent_wind_speed_min = 0.01 m s-1` floor over a melting surface under very cold air the
# Richardson number reaches ~ -10^5 and the solved `ζ` is of the same order. That is not a
# stability regime — it is the wind floor showing through — and Monin-Obukhov theory has no
# observational support anywhere near it (Högström's fits span `|ζ| <~ 2`). Bounding `ζ`
# rather than the fluxes keeps them a continuous, monotone function of `T_surface`, which the
# implicit solver's Newton iteration needs.
const ZETA_UNSTABLE_MIN = -100.0

# Free convection over snow-free ground (`lower_boundary = :ground`): the boundary-layer scale
# height `z_i` [m] of the free-convection velocity `w* = (z_i·g·Q_0v/T)^{1/3}`, set to 1000 m in
# the ECMWF IFS "since only the order of magnitude matters" (ECMWF, 2018, Part IV, eq. 3.18;
# Beljaars, 1995), and the fixed-point iteration that solves `w*` together with the fluxes it
# sets: at most `FREE_CONVECTION_ITERATIONS` steps, stopping when `w*` changes by less than
# `FREE_CONVECTION_TOLERANCE` [m s-1]. The iteration contracts (`w*³ ∝ U_e`, so the
# fixed-point slope is about 1/3).
const FREE_CONVECTION_HEIGHT = 1000.0
const FREE_CONVECTION_ITERATIONS = 30
const FREE_CONVECTION_TOLERANCE = 1e-6

# Newton steps on ln|ζ| in `obukhov_stability`. Four steps from the neutral first guess reach
# the converged Monin-Obukhov solution to 1e-12 in the transfer coefficient for -100 < ζ < 1
# and to 5e-5 for any ζ reached with |Ri| ≤ 10^4; three steps leave errors of order 1e-6 and
# 3e-2 respectively.
const MO_NEWTON_STEPS = 4

# Range and node spacing of `StabilityTable`, in `q = ln|Ri|`. Below `STABILITY_TABLE_RI_MIN` the
# transfer functions are linear in `Ri` to better than 1e-9; above `STABILITY_TABLE_RI_MAX` (stable
# only, reached at the wind-speed floor) the lookup solves exactly. The spacing holds the cubic
# Hermite interpolation error below 1e-8 relative in `ζ` and in the transfer coefficient, and
# below 5e-7 in `d ln(F_m F_h)/d ln|Ri|`, whose interpolation is one order less accurate.
const STABILITY_TABLE_RI_MIN = 1e-9
const STABILITY_TABLE_RI_MAX = 1e7
const STABILITY_TABLE_DQ = 0.005

# How close to `density_ice` counts as "firn has become ice" when sizing the initial
# column. Densification laws approach ice *asymptotically*, so no finite depth ever
# reaches it to within a float epsilon — testing against `D_TOLERANCE` would report
# "never reached ice" for every column. 0.5 kg m-3 is well below the uncertainty of
# any densification law and far below one output digit.
const DENSITY_FIRN_TOLERANCE = 0.5     # [kg m-3]

# Convergence tolerance on the albedo/melt fixed point in the initial guess. This is
# an initial state a spinup then relaxes, so resolving the albedo beyond ~1e-4 buys
# nothing and each iteration costs a full sweep of the forcing series.
const ALBEDO_FIXED_POINT_TOLERANCE = 1e-4

"""
    IMPURITY_EFFECTIVE_CELL_MAX

Largest effective impurity loading [ppmw] a cell holds, mobile (`impurity_effective`) or, per the
albedo depth, retained (`impurity_effective_retained / albedo_impurity_depth`); an albedo update sets
at most `IMPURITY_EFFECTIVE_MAX`, which is lower. Melting ice keeps
its impurity, so a thin cell on ice that melts and is buried again concentrates its load without
limit; held at this value, the excess is lost from the column. At 1000 ppmw the Gardner & Sharp
(2010) albedo is at its dark limit for every grain radius (0.14–0.17), so the cap changes no albedo;
above about 1e4 ppmw that formula brightens coarse grains again, which is not physical.
"""
const IMPURITY_EFFECTIVE_CELL_MAX = 1000.0


# Numerical boundary tolerances.
# These are float-safe offsets on branch comparisons (e.g. `x < threshold - D_TOLERANCE`).
# They are load-bearing, not arbitrary fudge factors: a state sitting exactly on a threshold
# is common (a cell at pore close-off, a dry cell at zero water), and without the offset the
# branch taken depends on the last bit of an accumulated float. Removing them moves output.
# Values are centralized here so there is a single source of truth.
const D_TOLERANCE = 1e-11              # density / depth comparisons
const T_TOLERANCE = 1e-10              # temperature-gradient branch boundaries
const W_TOLERANCE = 1e-13              # surface (top-cell) water presence
const WATER_TOLERANCE = 1e-13          # pore water presence
const GDN_TOLERANCE = 1e-10            # grain dendricity / sphericity [0,1] clamps
const E_TOLERANCE = 1e-3               # energy-conservation check [J] (verbose only)
const M_TOLERANCE = 1e-3               # mass-conservation check [kg m-2] (verbose only)
const Z_TOLERANCE = 1e-9               # column-depth conservation check [m]
const T_BOTTOM_TOLERANCE = 1e-3        # Dirichlet bottom-cell drift check [K] (verbose only)
const T_MELT_SWITCH_TOLERANCE = 1e-4   # emissivity melt-switch temperature offset [K]

"""
    DT_MIN_WARN

Smallest stable sub-timestep the thermal solver will accept without warning [s]. Below
this, the Von Neumann stability limit has collapsed, which in practice means a near-zero
`dz` cell rather than a genuinely stiff column.

`ExplicitThermal` only. `ImplicitThermal` is unconditionally stable, never consults
`_max_safe_dt`, and so never warns however thin a cell becomes.
"""
const DT_MIN_WARN = 1e-4

"""
    THERMAL_EXPLICIT_SAFETY_FACTOR

Fraction of the diffusive stability limit (`_max_safe_dt`) the explicit sub-step may use. Default
of `mp.thermal_explicit_safety_factor`; `ExplicitThermal` only.

The limit is exact for the diffusion stencil at the start of the forcing step; the factor covers
the change of the heat capacity and conductivity within the step. The surface energy balance
needs no stability margin: it is linearized in the surface cell's new temperature, which makes
its feedback stable at any sub-step. A separate bound, `THERMAL_SURFACE_STEP_FRACTION` of the
surface relaxation time, keeps the surface flux accurate. 0.8 is inherited from the MATLAB model. Runs that want no
stability limit at all should use `ImplicitThermal`, which is unconditionally stable and does not
consult this.
"""
const THERMAL_EXPLICIT_SAFETY_FACTOR = 0.8

# Fraction of the surface cell's relaxation time `C₁/(G₁ + |Λ|)` that bounds the explicit
# sub-step (see `_surface_relaxation_dt`). The linearized surface flux is stable at any step, so
# this bound is for accuracy: the flux over a sub-step is first order in the step relative to the
# relaxation time. At 0.5 the hour-mean turbulent flux of a thin surface cell under 15 m s-1 of
# cold wind is within 1.3% of its value at a 16x smaller step; at 1.0 it is 2.6%. At 0.25, two-year
# melt and refreeze on the `test_1` forcing, and on it at +4 K, are within 0.4% of a
# time-converged run, for a runtime within 1% of 0.5.
const THERMAL_SURFACE_STEP_FRACTION = 0.25

# Kelvin below the melting point at which the surface flux slope is taken to size the explicit
# sub-step (see `_thermal_solve_ground!`): the slope is set to zero at the melting point itself.
const THERMAL_SURFACE_SLOPE_OFFSET = 0.01


# --- ImplicitThermal solver ---
#
# Newton convergence on the surface energy balance. The iterate is the surface temperature, so
# the tolerance is in kelvin, and 1e-10 matches `T_TOLERANCE`: converging harder than the
# branch boundaries elsewhere in the model can resolve buys nothing. Convergence is quadratic
# once the residual is small, so this typically costs one iteration more than 1e-6 would.
#
# The iteration count is a safety net, not an expected path. Divergence is not possible in the
# usual sense — the linearized surface slope `Λ ≤ 0` strengthens an already diagonally dominant
# M-matrix — but the two discontinuities held outside the loop (the emissivity melt switch and
# the LV/LS latent-heat switch at `turbulent_heat_flux.jl:107`) can make the residual chatter
# at the melting point rather than settle. Stopping at 20 and accepting the last iterate is
# correct there: the flux actually applied is the true nonlinear flux at that iterate, so the
# column still conserves energy exactly, only the surface balance is left slightly unsatisfied.
const THERMAL_IMPLICIT_T_TOLERANCE = 1e-10
const THERMAL_IMPLICIT_MAX_ITERATIONS = 20

# Smallest damping weight the surface-row Newton iteration will apply to its own step.
#
# Fourteau et al. (2026) Sect. 3.1.3 notes that Newton's method "is not globally convergent" and
# pairs its fixed iteration cap with a fallback rather than accepting whatever the cap returns.
# GEMB needs the same guard for the same structural reason, but *not* their remedy: theirs is
# adaptive timestep halving, driven by the corner points of a regularized water-retention curve
# that GEMB (a bucket scheme, with no matric potential) does not have.
#
# What GEMB's iteration actually does when it fails was measured over a year of 3-hourly
# synthetic forcing, 3.77M sub-step solves. 39% of solves reached the 20-iteration cap
# unconverged, and tracing the iterates shows why: they are **limit cycles**, not divergence —
# 2-cycles and 3-cycles of amplitude ~0.02 K (median; p90 0.105 K, max 2.7 K), many of them
# straddling 273.15 K, i.e. chattering across the LV/LS latent-heat switch and the emissivity
# melt switch held outside the loop. Sub-step halving was implemented first and rejected on the
# measurement: it reduces the residual 26x (0.46 K to 0.017 K median) but converges almost
# nothing, because the cycle is set by a discontinuity in the residual, not by the step size —
# failures persisted at the maximum halving depth with mean depth 5.34 of 6.
#
# Damping addresses the measured mode directly: the weight is halved whenever a step fails to
# shrink, which contracts a cycle onto its own mean. It cut non-convergence 44x, from 1,480,242
# solves to 33,771 (0.9% of solves), at no measurable runtime cost (5.44 s against 5.42 s), and
# without a fallback path that would have to be maintained.
#
# The floor stops the weight underflowing to zero, which would freeze the iterate and report the
# initial guess as the answer. 2^-10 is ~1e-3: ten halvings is already more than the 20-iteration
# cap can consume, so this is a guard rather than a tuned value.
#
# Converged solves are bit-identical to the undamped iteration: the residual falls monotonically
# on the quadratic path, so `weight` never leaves 1.0 and the update is exactly the Newton step.
const THERMAL_IMPLICIT_DAMPING_FLOOR = 2.0^-10


"""
    THERMAL_IMPLICIT_DT_TARGET

Target sub-step [s] for `ImplicitThermal`, and the ceiling on the resulting count.

Backward Euler is unconditionally stable, so this is an *accuracy* control, not a stability
one — the distinction that makes the implicit path cheap. The count is bounded by how fast the
surface forcing changes and is independent of the cell count, of `dz`, and of the stiffest
cell in the column, unlike the explicit path's ~29 sub-steps.

Calibrated on a year of 3-hourly synthetic forcing (264-cell column, no spinup), comparing
whole-model output against a finely sub-stepped implicit run at 168.75 s. RMS temperature
differences [K] and the annual melt difference:

  target [s]   n_sub(3h)   RMS surface   RMS interior   Δmelt      runtime
     5400          2          1.164         0.143       -2.46%      —
     2700          4          0.526         0.140       -1.66%      —
     1800          6          0.419         0.126       -1.19%     3.6 s
      900         12          0.341         0.141       -1.03%     5.8 s
      450         24          0.272         0.119       -0.08%     9.6 s

Runtimes re-measured after the static condensation of the interior rows (2.67x); the accuracy
columns are unchanged by it, since it alters only how the same solve is factorized.

900 s is the knee: melt is within ~1% and the surface RMS has come down 3.4x from the
two-sub-step case, while halving again costs 79% more runtime for 0.07 K.

The interior column is *not* converging in this table — it floors at ~0.13 K regardless of
target. That floor is not solver error: `manage_layer_thickness` merges and splits on discrete
thickness thresholds, so a single flipped merge changes the deep discretization by more than
the time integration does. Whole-model differencing therefore cannot resolve implicit accuracy
below ~0.13 K, which is why the surface RMS and the melt total are what this is tuned on.
"""
const THERMAL_IMPLICIT_DT_TARGET = 900.0
const THERMAL_IMPLICIT_SUBSTEPS_MAX = 64

"""
    AQUIFER_TOLERANCE

Diagnostic threshold, not a branch tolerance: how far above irreducible a cell must be for
`aquifer_diagnostics` to call it saturated. Deliberately loose, and expressed as a fraction
of the cell's pore space rather than as a mass.

The reason is physical, not arithmetic. `calculate_melt` leaves a retaining cell at exactly
its irreducible water, but `calculate_density` then compacts the cell in the same timestep,
shrinking the pore space that irreducible water was computed against. The cell is left
marginally over-saturated — a genuine excess of order 1e-4 kg m-2 per timestep, which
accumulates between melt events. A mass threshold cannot separate that from a thin aquifer,
because the two differ in saturation, not in mass: compaction residue sits ~1e-7 of pore
space above irreducible, while ponded water reaches 1e-1 to 1. Nothing in the physics reads
this; it only decides what `aquifer_diagnostics` reports.
"""
const AQUIFER_TOLERANCE = 1e-3         # standing-water detection [fraction of pore space]

# The "not requested" sentinel for the opt-in per-cell viscosity diagnostic. A shared, empty
# `Vector{Float64}` rather than `nothing` so that `gemb_core`'s `flux` NamedTuple has one
# concrete type regardless of `mp.output_viscosity`; see the note in `gemb_core.jl`. Shared
# rather than allocated per call because it is never written to — every write site tests
# `isempty` first — so there is nothing to alias.
const NO_VISCOSITY = Float64[]

# The "not supplied" default of `calculate_density`'s `grain_dendricity`/`grain_sphericity`
# keywords. Only `:Crocus`/`:CrocusPure` read them, and those throw on an empty vector. Never
# written to, so sharing it aliases nothing.
const NO_GRAIN_STATE = Float64[]

"""
    energy_tolerance(E_reference)

Absolute tolerance [J] for a verbose-only energy-conservation check whose budget totals
`E_reference`.

`E_TOLERANCE` alone is a *relative* 1e-14 against a deep column's ~1e11 J of enthalpy, which
only ever passed because both sides of the check were bit-identical arithmetic. Working in
enthalpy adds real round-trip noise (~3e-6 J per deep-cell merge), so every check is
relative-with-floor: the floor keeps small columns strict, the relative term scales with the
budget being checked.
"""
@inline energy_tolerance(E_reference::Real) = max(E_TOLERANCE, 1e-12 * abs(E_reference))

# Default convergence of `gemb_spinup`: firn-air-content drift [m of air per year] and the ceiling
# [simulated years] it shares with `gemb_spinup_ground`. See the `gemb_spinup` docstring and
# [`spinup_drift_fac_per_year`](@ref).
#
# The drift tolerance is a fraction of the column's burial rate, the mean snowfall in metres of ice per year,
# bounded below and above. A spinup that exits at tolerance `s` leaves the column drifting by up to `s` a year,
# and how much that matters is set by how fast snow is buried: 1 cm a year is under 1 % of the burial of a
# temperate glacier but about 14 % at a dry, cold plateau site (65 kg m-2 yr-1). At 2 % of burial the tolerance
# stays at the upper bound wherever more than about 460 kg m-2 of snow falls a year, which includes most glaciers,
# and tightens only where firn relaxes slowly: to about 1 mm a year on the East Antarctic plateau.
# The initial guess (`steady_state_profile`) grows grains in sub-steps of at most this many seconds:
# the metamorphism laws are explicit rates fitted for model steps of hours, while one march step near
# the surface spans months of burial and would in a single step carry fresh snow to the grain cap.
const GRAIN_MARCH_SUBSTEP = 21600.0
# Age [yr] of the parcel beyond which the initial guess grows its grains in one step per march step.
const GRAIN_MARCH_SUBSTEP_AGE = 5.0
# Period [s] of the weather-scale temperature wave the initial guess applies to its grain stencil,
# and the window [days] of the running mean the summary measures that wave's amplitude against.
const SYNOPTIC_PERIOD = 5 * 86400.0
const SYNOPTIC_WINDOW_DAYS = 31

const SPINUP_DRIFT_FAC_PER_YEAR = 0.01
const SPINUP_DRIFT_FAC_PER_YEAR_MIN = 1.0e-4
const SPINUP_DRIFT_FAC_BURIAL_FRACTION = 0.02
const SPINUP_SIMULATION_YEARS_MAXIMUM = 5000
# Largest trend [K per cycle] of the base temperature over the last `drift_window` cycles at which a
# `base_temperature = :zero_flux` spinup counts its base as settled. A trend, not a bound on each cycle's step: at a
# melt site the bottom of the active layer moves with each cycle's percolation depth, so the base keeps stepping by
# about 0.1 K around a settled level (KAN_U: 2.6–4.0 m of percolation, base sd 0.13 K) and a per-step bound is never
# met.
const SPINUP_BASE_TEMPERATURE_TOLERANCE = 0.005
# Depth [m] below the deepest percolation of a cycle at which a `base_temperature = :zero_flux` spinup takes the
# active layer to end.
const SPINUP_BASE_ACTIVE_MARGIN = 1.0
# Largest secant step of a `base_temperature = :zero_flux` spinup, as a multiple of the cycle's residual.
const SPINUP_BASE_SECANT_LIMIT = 4.0
