using Oceananigans.Units: minutes, days
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.Fields: Field, compute!
using Oceananigans.Grids: Center, Face, node
using ClimaOcean: henyey_diffusivity

function default_maximum_search_radius(grid)
    Nx, Ny, _ = size(grid)
    return max(5, ceil(Int, 3 / ((360 / Nx + 180 / Ny) / 2)))
end

default_river_spread_radius(grid)        = 1.2
default_river_spread_radius(::ORCA1GRID) = nothing

default_river_spread_cells(grid)        = nothing
default_river_spread_cells(::ORCA1GRID) = 8

default_κ_skew(grid)        = nothing
default_κ_skew(::ORCA1GRID) = 800

default_κ_symmetric(grid)        = nothing
default_κ_symmetric(::ORCA1GRID) = 800

default_momentum_advection_order(grid)        = nothing
default_momentum_advection_order(::ORCA1GRID) = 5

default_biharmonic_timescale(grid)             = 50days
default_biharmonic_timescale(::ORCATPivotGRID) = nothing

default_barotropic_substeps(grid)             = 100
default_barotropic_substeps(::ORCA1GRID)      = 300
default_barotropic_substeps(::ORCATPivotGRID) = 200

# the Courant number above which the vertical advection is implicit
default_advection_cfl(grid)        = 0.5
default_advection_cfl(::ORCA1GRID) = 1

default_momentum_advection(grid, time_discretization)        = WENOVectorInvariant(; vorticity_order = 9, time_discretization)
default_momentum_advection(::ORCA1GRID, time_discretization) = WENOVectorInvariant(order = 5; time_discretization)

default_eddy_closure(grid)        = nothing
default_eddy_closure(::ORCA1GRID) = TriadIsopycnalSkewSymmetricDiffusivity(κ_skew = 500, κ_symmetric = 800)

# ClimaOcean's `henyey_diffusivity` as a field, which spares the tracer tendency kernels a node lookup and a `sind`
# on every vertical face of every tracer (from OMIPSimulations). It is not flat in x: on the tripolar grid latitude
# varies along i north of the grid's bend.
@inline henyey_diffusivityᶜᶜᶠ(i, j, k, grid) = henyey_diffusivity(node(i, j, k, grid, Center(), Center(), Face())..., 0)

function henyey_diffusivity_field(grid)
    κ = Field(KernelFunctionOperation{Center, Center, Nothing}(henyey_diffusivityᶜᶜᶠ, grid))
    compute!(κ)
    fill_halo_regions!(κ)
    return κ
end

default_background_diffusivity(grid)        = VerticalScalarDiffusivity(κ = henyey_diffusivity_field(grid), ν = 3e-5)
default_background_diffusivity(::ORCA1GRID) = VerticalScalarDiffusivity(κ = 1e-5, ν = 3e-5)

default_Δt(grid)                 = 30minutes
default_Δt(::ORCA1GRID)          = 90minutes
default_Δt(grid::ORCATPivotGRID) = is_orca_twelfth(grid) ? 6minutes : 20minutes

# T and S at 7th order and the extra and biogeochemical tracers at 5th, as in OMIPSimulations. Every tracer is named,
# because `ocean_simulation` gives any it is not told about an explicit `WENO(order = 5)`.
# Past a boundary the stencil continues with the last wet value (`ContinuedExtrapolation`) rather than the default
# `MinmodExtrapolation`, whose linear extrapolation can continue a tracer which decays towards the coast below zero.
# (The OAEMIP historical runs ended the reconstruction in first-order upwind next to land, `boundary_scheme =
# UpwindBiased(order = 1)`, which Oceananigans no longer has.)
function tracer_advection_schemes(tracers, biogeochemistry, time_discretization)
    temperature_salinity = WENO(; order = 7, time_discretization, boundary_extrapolation = ContinuedExtrapolation())
    other = WENO(; order = 5, time_discretization, boundary_extrapolation = ContinuedExtrapolation())
    other_names = filter(name -> name ∉ (:T, :S), (something(tracers, ())..., required_biogeochemical_tracers(biogeochemistry)...))
    return merge((T = temperature_salinity, S = temperature_salinity),
                 NamedTuple(name => other for name in other_names))
end
