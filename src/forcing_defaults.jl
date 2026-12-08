# What `forced_ocean_simulation` gives a biogeochemistry unless told otherwise: the forcing of the OAEMIP historical
# runs' preindustrial spin-up

using Oceananigans: Forcing
using Oceananigans.OutputReaders: Cyclical
using Oceananigans.Units: days

#####
##### Land
#####

"""
    default_land(grid; kwargs...)

JRA55-do's river and iceberg fresh water on `grid`, as `forced_ocean_simulation` builds it.
"""
default_land(grid;
             jra55_dataset = MultiYearJRA55(),
             jra55_dir = forcing_dir[],
             start_date = DateTime(1958, 1, 1),
             end_date = DateTime(2018, 1, 1),
             forcing_cycle = forcing_period(jra55_dataset, start_date, end_date),
             time_indexing = Cyclical(forcing_cycle),
             backend_size = 50) =
    JRA55PrescribedLand(grid;
                        dir = jra55_dir,
                        dataset = jra55_dataset,
                        start_date,
                        end_date,
                        time_indices_in_memory = backend_size,
                        time_indexing,
                        prefetch = true,
                        maximum_search_radius = default_maximum_search_radius(grid),
                        spread_radius = default_river_spread_radius(grid),
                        maximum_spread_cells = default_river_spread_cells(grid))

#####
##### Rivers: the corrected RivR2O loads (scripts/rivers)
#####

# PO₄ from DIP (IMAGE-GNM's total P), no river DOP or POP (the files' are zero), the POC into DIC with the DIC and
# DOC, and the alkalinity from `Alk` (10⁶ mol yr⁻¹ → mmol s⁻¹)
const CORRECTED_RIVER_INPUTS = merge(DEFAULT_RIVER_INPUTS,
                                     (PO₄ = (DIP = 1e9 / 30.97 / yr,), DOP = (DOP = 1e9 / 30.97 / yr,), POP = (POP = 1e9 / 30.97 / yr,),
                                      DIC = merge(DEFAULT_RIVER_INPUTS.DIC, (POC = DEFAULT_RIVER_INPUTS.DIC.DIC,)),
                                      Alk = (Alk = 1e9 / yr,)))

"""
    default_river_fluxes(grid, biogeochemistry; land, years = 1901:1910, river_inputs, river_dir)

The mean river loads of `years` in the corrected RivR2O files, as constant top flux boundary conditions for the
tracers of `biogeochemistry` which have one.
"""
function default_river_fluxes(grid, biogeochemistry;
                              land,
                              years = 1901:1910,
                              river_inputs = CORRECTED_RIVER_INPUTS,
                              river_dir = corrected_river_directory())

    river_tracers = filter(tracer -> haskey(river_inputs, replicated_tracer(tracer)), required_biogeochemical_tracers(biogeochemistry))
    isempty(river_tracers) && return NamedTuple()

    return RivR2OSurfaceFlux(grid; forced_tracers = river_tracers, input_tracers = river_inputs, climatology = true,
                             full_dir = river_dir, start_year = first(years), end_year = last(years), land)
end

#####
##### The neritic CaCO₃ sink, added to the rivers' fluxes
#####

"the sum of two surface fluxes"
struct SummedSurfaceFluxes{A, B} <: Function
    first :: A
    second :: B
end

Adapt.adapt_structure(to, flux::SummedSurfaceFluxes) = SummedSurfaceFluxes(adapt(to, flux.first), adapt(to, flux.second))

@inline Oceananigans.BoundaryConditions.getbc(flux::SummedSurfaceFluxes, i, j, grid, clock, fields) =
    Oceananigans.BoundaryConditions.getbc(flux.first, i, j, grid, clock, fields) + Oceananigans.BoundaryConditions.getbc(flux.second, i, j, grid, clock, fields)

"""
    default_neritic_sink(grid, river_fluxes)

A `NeriticCalciteSink` at its default rate with the pattern of the rivers' alkalinity in `river_fluxes` (constant
fluxes, as `default_river_fluxes` gives), or `nothing` if they bring none.
"""
function default_neritic_sink(grid, river_fluxes)
    n = findfirst(name -> replicated_tracer(name) == :Alk, keys(river_fluxes))
    isnothing(n) && return nothing

    flux = river_fluxes[n].condition
    flux isa Field || throw(ArgumentError("the rivers' alkalinity flux is not a constant field: give `neritic_sink` its pattern"))

    return NeriticCalciteSink(grid, flux)
end

with_neritic_sink(surface_fluxes, ::Nothing) = surface_fluxes

function with_neritic_sink(surface_fluxes, neritic_sink)
    sink_fluxes = neritic_sink_fluxes(neritic_sink, keys(surface_fluxes))

    return merge(surface_fluxes, NamedTuple{keys(sink_fluxes)}(map(keys(sink_fluxes)) do name
        SummedSurfaceFluxes(surface_fluxes[name], sink_fluxes[name])
    end))
end

#####
##### Iron: CESM2's aerosol deposition and the sedimentary source
#####

"the scavenging of a biogeochemistry's iron, or `nothing`"
iron_scavenging_scheme(biogeochemistry) = nothing
iron_scavenging_scheme(bgc::DiscreteBiogeochemistry{<:NutrientsPlanktonDetritus}) = iron_scavenging_scheme(bgc.underlying_biogeochemistry.nutrients.iron)
iron_scavenging_scheme(iron::SimpleIron) = iron.scavenging

# the dust's iron dissolves through the column as the scavenging takes the dust to fall, from the same surface field
dust_iron_forcing(dust, scavenging) = InterpolatedIronDust(dust; hard_fraction = 0.98, dissolution_length = 400)

dust_iron_forcing(dust, scavenging::DustBallastedScavenging) =
    InterpolatedIronDust(dust; hard_fraction = scavenging.hard_fraction, dissolution_length = scavenging.dissolution_length,
                               surface_dust = scavenging.surface_dust)

"""
    default_iron_forcing(grid, biogeochemistry; climatology_cycle, dust, surface_iron_flux, sediment_iron_file)

The forcing of `Fe`, as `(; Fe = (...))`: the iron dissolving from the sinking `dust`, the bioavailable
`surface_iron_flux` into the top cell (both CESM2's CMIP6 aerosol deposition of 1849, repeated every
`climatology_cycle`, unless given: `CESMDeposition`) and the sedimentary source of `sediment_iron_file` (downloaded
if it is not there: `download_forcing_data`). If the
biogeochemistry's iron is scavenged by a `DustBallastedScavenging`, the dust it reads is this dust.
"""
function default_iron_forcing(grid, biogeochemistry;
                              climatology_cycle = nothing,
                              dust = CESMDeposition(grid, :dust; year = 1849, time_indexing = Cyclical(climatology_cycle)),
                              surface_iron_flux = CESMDeposition(grid, :iron_flux; year = 1849, time_indexing = Cyclical(climatology_cycle)),
                              sediment_iron_file = download_forcing_data("sediment_iron_all_depths.jld2",
                                                                         joinpath(bgc_dir[], "sediment_iron", "sediment_iron_all_depths.jld2")))

    return (; Fe = (dust_iron_forcing(dust, iron_scavenging_scheme(biogeochemistry)),
                    SurfaceIronFlux(surface_iron_flux),
                    sediment_iron_forcing(grid, sediment_iron_file)))
end

#####
##### Ideal age
#####

# ages by 1 s per second, relaxed to zero in the surface cell over `τ`
@inline age_tendency(i, j, k, grid, clock, fields, τ) = @inbounds ifelse(k == grid.Nz, -fields.age[i, j, k] / τ, one(grid))

age_forcing() = Forcing(age_tendency, discrete_form = true, parameters = 1days)
