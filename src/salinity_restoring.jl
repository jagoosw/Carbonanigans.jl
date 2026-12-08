#####
##### Surface salinity restoring (from OMIPSimulations' src/omip_simulation.jl, as ClimaOcean's `omip_ocean` builds it)
#####

"""
    salinity_surface_restoring(grid, dataset; restoring_dir, piston_velocity, time_indexing = Cyclical())

A restoring of the surface salinity to `dataset` (e.g. `WOAMonthly()`) with `piston_velocity` (m / day), applied
uniformly in space and as a `ConservativeSurfaceFluxRestoring`, which adds no net salt globally. It is one of the
`additional_surface_fluxes` of the ocean, and is refreshed by a `ConservativeSurfaceFluxRestoringCallback`.

The Practical Salinity of the dataset is converted to Absolute Salinity. `time_indexing` sets how the climatology
cycles, e.g. `Cyclical(365.25days)` to keep it in phase with a multi-year forcing cycle; the default infers the period
from the dataset's dates.
"""
function salinity_surface_restoring(grid, dataset; restoring_dir, piston_velocity, time_indexing = Cyclical())
    top_cell_thickness = Δzᶜᶜᶜ(1, 1, size(grid, 3), host_grid(grid))

    metadata = Metadata(:salinity; dir = restoring_dir, dataset)

    restoring = DatasetRestoring(metadata, architecture(grid);
                                 rate = piston_velocity / (top_cell_thickness * days),
                                 time_indexing,
                                 time_indices_in_memory = length(metadata))

    convert_to_absolute_salinity!(restoring.field_time_series)

    return ConservativeSurfaceFluxRestoring(SurfaceFluxRestoring(restoring), grid)
end
