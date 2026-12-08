# The rivers' loads at their dates (from OAEMIP's scripts/historical.jl, the historical runs' rivers)

using Dates: DateTime
using Statistics: mean
using Oceananigans.OutputReaders: Clamp
using Oceananigans.Units: days

"""
    transient_river_fluxes(grid, river_tracers; river_inputs, river_dir, land, clock_start_date, mean_years, years = 1901:2024)

The rivers' loads at their dates, as top flux boundary conditions for `river_tracers`: the annual loads of the files'
years at the middle of each year on a clock whose zero is `clock_start_date`, and before them the mean of `mean_years`
at the middle of the year before the first, so that a spin-up's rivers are held until then (`Clamp()` holds the first
and the last value outside the nodes, and interpolates between them inside).

`RivR2OSurfaceFlux(...; climatology = false)` wraps its series (`Cyclical`, always) and puts year Y at
(Y − start_year + 0.5) × 365 days of a clock it takes to be zero on 1 January of `start_year`. Here its mapped loads
(`river_load_data`, cached in the rivers' directory on first use: mouths × years, mmol s⁻¹) are given to its `RiverLoad`
with times of our own. They are a range (a mean year, 365.2425 days, apart: within a day of each year's middle over
the 124 years), which a GPU kernel indexes by arithmetic.
"""
function transient_river_fluxes(grid, river_tracers; river_inputs, river_dir, land, clock_start_date, mean_years, years = 1901:2024)
    names = replicated_tracers(river_tracers) # each replicate has its DIC's or Alk's

    loads, _, source_map, offsets = river_load_data(grid; forced_tracers = names, input_tracers = river_inputs, climatology = false,
                                                    full_dir = river_dir, start_year = first(years), end_year = last(years), land)

    mean_columns = (first(mean_years) - first(years) + 1):(last(mean_years) - first(years) + 1)

    # the mean first: the same columns `climatology = true` averages for the spin-up
    series = map(names) do name
        load = loads[name]
        size(load, 2) == length(years) || error("the river loads of $name have $(size(load, 2)) years, not the $(length(years)) of $years")
        hcat(mean(view(load, :, mean_columns), dims = 2), load)
    end

    series = NamedTuple{names}(series)

    # the middle of a 365-day year is 12:00 on 2 July
    first_time = period_to_seconds(DateTime(first(years) - 1, 7, 2, 12) - clock_start_date)
    times = range(first_time; step = 365.2425days, length = length(years) + 1)

    total(name, column) = sum(Float64, view(series[name], :, column)) * 365days / 1e15 # Tmol yr⁻¹
    @info "Transient rivers, Tmol yr⁻¹ in the mean of $mean_years (held until model day $(first_time / days)) → $(first(years)) → $(last(years)) " *
          "(held from model day $(last(times) / days)): " * join(("$name $(total(name, 1)) → $(total(name, 2)) → $(total(name, length(times)))" for name in names), ", ")

    # the loads moved to the device as for the cyclical series, then their wrapping in time replaced
    cyclical = build_river_loads(architecture(grid), names, series, collect(times), source_map, offsets)

    fluxes = map(cyclical) do load
        river_surface_flux(grid, RiverLoad(load.source_load, Clamp(), times, load.map, load.target_offset))
    end

    return replicate_river_inputs(fluxes, river_tracers)
end
