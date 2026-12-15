# The profile and output layers of a `lower_boundary = :prescribed` column, whose time loop is
# `_gemb_ground`'s.
#
# The profile holds `ground_snow_cells_max` rows, surface first: the snow cells
# (`material = MATERIAL_SNOW`, possibly none), then empty slots (`MATERIAL_EMPTY`). It is the
# layout of `ground_column.jl` with no ground cells, and is built and split by the same helpers
# with a ground column of zero cells.

# Monolevel layers of a prescribed-base run in output order.
const PRESCRIBED_MONOLEVEL_LAYERS = (:melt, :runoff, :refreeze, :evaporation_condensation,
    :shortwave_net, :longwave_net, :heat_flux_sensible, :heat_flux_latent, :heat_flux_basal,
    :albedo_broadband, :blowing_snow, :percolation_depth, :ice_slab_thickness, :ice_slab_depth,
    :temperature_air, :precipitation, :rain, :temperature_base, :snow_depth,
    :snow_water_equivalent)

# The ground column of zero cells that gives the prescribed-base profile its layout.
_no_ground(mp::ModelParameters) = ground_column(mp, Float64[])

"""
    initialize_profile_prescribed(mp) -> profile::DimStack

The initial column of `lower_boundary = :prescribed`: no snow, `mp.ground_snow_cells_max` empty
slots. The profile carries the `RESTART_LAYERS` and `material`.
"""
function initialize_profile_prescribed(mp::ModelParameters)
    validate_parameters(mp)
    e = Float64[]
    state = _ground_state_vectors(mp, _no_ground(mp), e, e, e, e, e, e, e, e, e, e, e, e)
    zdim = Z(1:length(state.dz); metadata=cf_layer_index_attributes())
    layers = NamedTuple(l => DimArray(getfield(state, l), (zdim,))
                        for l in (RESTART_LAYERS..., :material))
    return DimStack(layers; layermetadata=cf_layermetadata(layers; time_axis=false))
end
