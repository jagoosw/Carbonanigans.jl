# The forcing of the last stage of the historical run (scripts/historical.jl with STAGE=era5): ERA5 corrected onto
# JRA55-do, from 1 January 2020, where our JRA55-do files end, to 1 January 2026, where our ERA5 files end
# (notes/era5_switch_handoff.md, section 3). The atmosphere's type is fixed when the model is built, so the stage is a
# build of its own which starts from the JRA55-do stage's checkpoint of 1 January 2020 with its clock set back to
# zero. This file is only the forcing; everything else (grid, physics, biogeochemistry, tracers, callbacks, outputs,
# the pickup) is the historical script's, which includes it and calls
#
#   land = era5_land(grid; start_date, end_date)
#       in the place of `JRA55PrescribedLand`, before the ocean is built (the ocean takes `land.river_routing`, and
#       `RivR2OSurfaceFlux` takes `land`, as in scripts/pi_spinup.jl). ERA5 has no runoff, so it is still JRA55-do's
#       rivers and icebergs, whose record ends with 2019: its last 10 years are looped from 1 January
#       2020 (`LoopedRecordTime`, scripts/looped_record_time.jl). With the default 10 the run reads 2010 to 2015 once,
#       in order, so the runoff keeps its year to year changes; the loop is whole mean years (365.2425 days), so it
#       starts at 13:48 UTC on 31 December 2009 and stays within a day of the calendar
#
#   era5 = era5_atmosphere_and_radiation(grid; start_date, end_date, atmosphere_tracers)
#       It returns (; atmosphere, build_radiation, atmosphere_correction, radiation_correction), every one a keyword
#       of `forced_ocean_simulation`, so it can be given whole (`build_radiation` makes the radiation from the albedo
#       of the sea ice `forced_ocean_simulation` builds: its thickness, snow and surface temperature):
#       forced_ocean_simulation(grid; land, era5..., start_date, end_date, stop_time, ...)
#
#   era5_last_record(; start_date, end_date)
#       the date of the last ERA5 record the stage reads (see "the end of the record" below)
#
# `start_date` is the run's time zero and must be 00 UTC on a 1 January (DateTime(2020, 1, 1)); `end_date` is
# DateTime(2026, 1, 1). `atmosphere_tracers` is the NamedTuple the JRA55-do stage gives `forced_ocean_simulation`
# (e.g. `(; pCO₂ = <0-D FieldTimeSeries>, pCO₂2 = ConstantField(284.32))`), built for a 2020 time zero; it goes to
# `ERA5PrescribedAtmosphere(...; tracers)`, which hands it to `PrescribedAtmosphere` as `JRA55PrescribedAtmosphere`
# does, and each tracer is then interpolated from its own grid and times whatever the atmosphere's.
#
# What is built, as scripts/physics_spinup_era5.jl with its CORRECTION set (the template, which has run):
#
#   * the atmosphere, `ERA5PrescribedAtmosphere` from the hourly 0.25° yearly files (`ERA5YearlySingleLevel`): 10 m
#     winds, 2 m temperature, specific humidity from the 2 m dewpoint and the mean sea level pressure, which is also
#     the pressure used. The winds are at 10 m and so are the temperature and humidity (`scalar_layer_height = 10`):
#     the correction maps ERA5's 2 m values onto JRA55-do's 10 m ones, so 2 m here would be wrong
#   * the precipitation, which is not corrected: the snow is ERA5's snowfall and the rain its total precipitation less
#     the snowfall, floored at zero, both the hourly accumulations as mean fluxes over each hour (NumericalEarth's
#     own treatment, nothing added here). ERA5's freshwater flux differs from JRA55-do's, so the global mean surface
#     salinity and sea level are to be watched across the switch
#   * the radiation, `ERA5PrescribedRadiation`: the downwelling shortwave and longwave as mean fluxes over each hour,
#     the ocean albedo 0.06 and the sea ice's `SeaIceAlbedo`, as `forced_ocean_simulation`'s JRA55-do radiation
#   * the correction (scripts/era5_monthly_correction.jl) of the correction file: the air temperature plus its
#     monthly offset, and the humidity, shortwave and longwave times their monthly factors, on the exchange grid at
#     every step before any flux is computed
#
# Nothing wraps. The template cycles ERA5 with `Cyclical(forcing_cycle)` because it is a spin-up; here every ERA5
# series has `Clamp()`, which interpolates linearly in time between the records, as any indexing does, and holds the
# last record after it in the place of going back to the first. Oceananigans' `Linear()` is not used because
# NumericalEarth refuses it for a series of window means (ERA5's precipitation, snowfall and radiation are means over
# the hour ending at their stamp, with their nodes at the half hours): it would extrapolate past the last node. The
# runoff's indexing is given a period of a thousand years, which no run reaches, so it never wraps either.
#
# The end of the record. ERA5 is asked for up to `end_date - Hour(1)`, as the template, so no file of 2026 is read. But
# NumericalEarth's list of the dataset's dates ends at 00 UTC on 31 December 2025 (`all_dates` of
# `ERA5YearlySingleLevel` is a range to DateTime("2025-12-31")), not at 23 UTC, although the files hold the whole day.
# With `end_date` 1 January 2026 the series therefore end a day early, with a warning from NumericalEarth, and a run
# to 1 January 2026 is forced over its last 24 hours with the fields of 00 UTC on 31 December held (the hourly means
# over their last 25.5 hours with the mean of 23 to 00 UTC on the 30th): no diurnal cycle on the last day, and no
# wrap. `era5_last_record` gives that date, so the historical script can stop there instead, and this file logs it.
# Without that limit the held span would be the last hour (1.5 hours for the means).
#
# The clock and the climatological correction. The ERA5 series' time zero is `start_date`, so the historical script
# restores the checkpoint and then sets the clock to zero (`Carbonanigans.set_restart_clock!(simulation.model, 0.0)`,
# which also reloads the forcing windows there, and `simulation.initialized = false`), as the template does with
# INITIAL_STATE_DIR. The correction is twelve monthly records dated in `start_date`'s year, with their nodes at the
# middle of each calendar month of that year, cycling every `climatology_cycle` as the run's other climatologies:
# the span from `start_date` to `end_date` divided by its whole number of years, 365.33 days for 2020 to 2025. 2020
# is a leap year, so the nodes from March on are a day later in the cycle than in a common year, and the cycle is
# 0.67 days shorter than 2020: over the six years the correction is between 0.67 days ahead of the calendar and 1.0
# day behind it, and back in phase on 1 January 2026. Give `forced_ocean_simulation` the same `start_date` and
# `end_date` (or the same `climatology_cycle`), so the salinity restoring and the chlorophyll cycle with it.
#
# What `forced_ocean_simulation` would still build from JRA55-do unless it is given: `land` (era5_land), `atmosphere`
# and `radiation` (here, the latter as `build_radiation`) and the two corrections (none by default). Leave `staging` false: with it the JRA55-do
# files of the run's dates are staged, and there are none after 2019. Its `forcing_cycle` is only used by those
# defaults, the staging and the default `climatology_cycle`. Its `biogeochemistry_interface_kwargs` default to the gas transfer velocity scaled for
# JRA55-do's winds (`base_transfer_velocity = JRA55()`); OceanBioME has an `ERA5()` scaling too, and the winds are
# not corrected, so which one the ERA5 stage uses is the historical script's choice.
#
# The environment. This needs NumericalEarth with the ERA5 changes of its jsw/omip-bgc-era5 branch (the `pressure`
# choice, the snowfall, the humidity and rain derived a window at a time, `scalar_layer_height`, the prefetch of a
# derived series), which this repository's pinned NumericalEarth has, and CDSAPI loaded
# (NumericalEarth's ERA5 `Downloads.download` methods are in its CDSAPI extension; every file already in the ERA5 directory
# is skipped, and this file stops first if one is missing, so nothing is downloaded). It stops with a message on a
# NumericalEarth without them.
#
# Hourly 0.25° ERA5 is about 15 times as much data per model year as 3-hourly 0.5° JRA55-do. Every series read from
# file is prefetched behind the compute, at the cost of a second window of each in GPU memory (about 4 GB at
# 72 hours), and needs Julia started with at least two threads; a reload that blocks is named by a PROBE_FTS
# line in the log.
#
# The settings are what the script had by default: the ERA5 files (<CDS variable>_<YYYY>.nc) in <bgc_dir>/ERA5, the
# ERA5 → JRA55-do correction file <bgc_dir>/era5_jra55_correction_2000-2019.nc (OAEMIP's
# scripts/era5_jra55_correction.jl), 72 hours of each ERA5 series in memory, and the last 10 years of the JRA55-do
# runoff (2010--2019) looped after 2019.

using Carbonanigans
using NumericalEarth, Oceananigans, Dates
using CDSAPI # NumericalEarth's ERA5 download methods, which skip the files already there
using Oceananigans.Architectures: architecture
using Oceananigans.OutputReaders: Clamp
using Oceananigans.Utils: prettytime

using Carbonanigans: mean_year, seconds_between # of Carbonanigans's `LoopedRecordTime`, as its ERA5 corrections

era5_directory()        = joinpath(Carbonanigans.bgc_dir[], "ERA5")
era5_correction_file()  = Carbonanigans.download_forcing_data("era5_jra55_correction_2000-2019.nc", # 0.6 GB
                                                              joinpath(Carbonanigans.bgc_dir[], "era5_jra55_correction_2000-2019.nc"))
era5_window()           = 72 # hours of each ERA5 series held in memory
era5_river_loop_years() = 10 # years of the end of the JRA55-do runoff looped after 2019

# the files the atmosphere and the radiation read, as scripts/download_era5_ncar.jl names them
const era5_file_variables = ["10m_u_component_of_wind", "10m_v_component_of_wind", "2m_temperature", "2m_dewpoint_temperature",
                             "mean_sea_level_pressure", "total_precipitation", "snowfall",
                             "surface_solar_radiation_downwards", "surface_thermal_radiation_downwards"]

# JRA55-do's runoff record, 1958--2019
const era5_river_record_start = DateTime(1958, 1, 1)
const era5_river_record_end   = DateTime(2020, 1, 1)

"the run's time zero must be the start of a year: the monthly correction and the looped runoff are dated from it"
function check_era5_dates(start_date, end_date)
    start_date == DateTime(year(start_date), 1, 1) ||
        error("the ERA5 stage's start_date must be 00 UTC on a 1 January (the clock's zero), not $start_date")
    end_date > start_date || error("the ERA5 stage's end_date ($end_date) is not after its start_date ($start_date)")
    start_date ≥ era5_river_record_end ||
        error("the ERA5 stage starts after JRA55-do's runoff record, on or after $era5_river_record_end, not on $start_date")
    return nothing
end

"""
    era5_last_record(; start_date, end_date)

The date of the last ERA5 record read by a stage from `start_date` to `end_date`: the hour before `end_date`, or the
last date NumericalEarth lists for the dataset if that is earlier (00 UTC on 31 December 2025). After it the fields
are held (`Clamp()`), so a run which is not to be forced by a held field stops here.
"""
function era5_last_record(; start_date, end_date)
    listed = last(NumericalEarth.DataWrangling.all_dates(ERA5YearlySingleLevel(), :temperature))
    return min(end_date - Hour(1), listed)
end

"""
    era5_land(grid; start_date, end_date, river_loop_years = 10)

JRA55-do's rivers and icebergs for a run whose time zero is `start_date`, on or after the end of their record
(1958--2019): the last `river_loop_years` of the record, looped. A `JRA55PrescribedLand`, so it has the
`river_routing` the ocean takes and `RivR2OSurfaceFlux` maps the river loads with.
"""
function era5_land(grid; start_date, end_date, river_loop_years = era5_river_loop_years())
    check_era5_dates(start_date, end_date)

    record_years = year(era5_river_record_end) - year(era5_river_record_start)
    1 ≤ river_loop_years ≤ record_years || error("river_loop_years must be between 1 and $record_years, not $river_loop_years")

    # the series' time zero is its first date (the daily means are stamped at 12 UTC)
    series_start = first(NumericalEarth.DataWrangling.Metadata(:river_freshwater_flux; dataset = MultiYearJRA55(),
                                                               start_date = era5_river_record_start,
                                                               end_date = era5_river_record_end,
                                                               dir = Carbonanigans.forcing_dir[])).dates

    # the whole run is after the record, so only the loop over its end is ever read. `LoopedRecordTime` also wraps
    # the run's time every `period`, for a spin-up's forcing cycle: a period no run reaches, so this one never does
    time_indexing = LoopedRecordTime(; run_start = start_date,
                                       period = 1000 * mean_year,
                                       record_start = era5_river_record_start,
                                       record_end = era5_river_record_end,
                                       series_start,
                                       before_years = river_loop_years,
                                       after_years = river_loop_years)

    loop_start = era5_river_record_end - Millisecond(round(Int, 1000 * river_loop_years * mean_year))
    run_length = seconds_between(start_date, end_date)

    @info "ERA5 stage: JRA55-do runoff, its last $river_loop_years years looped from $start_date " *
          "(from $loop_start to $era5_river_record_end every $(prettytime(river_loop_years * mean_year)))" *
          (run_length > river_loop_years * mean_year ? "; the run is longer than the loop, so it repeats" : "; the run does not reach the end of the loop")

    return default_land(grid; start_date = era5_river_record_start, end_date = era5_river_record_end, time_indexing)
end

"""
    era5_atmosphere_and_radiation(grid; start_date, end_date, atmosphere_tracers = NamedTuple(),
                                  climatology_cycle = <the mean year from start_date to end_date>)

The corrected ERA5 forcing of a run on `grid` whose time zero is `start_date` (00 UTC on a 1 January) and which ends
at `end_date`, as `(; atmosphere, build_radiation, atmosphere_correction, radiation_correction)`: keywords
of `forced_ocean_simulation`, which calls `build_radiation` with the albedo of the sea ice it builds (from its
thickness, snow and surface temperature); `atmosphere_tracers` (the CO₂ and any other gas) are the atmosphere's tracers;
`climatology_cycle` is the period the monthly correction cycles with, which must be the run's other climatologies'.
"""
function era5_atmosphere_and_radiation(grid;
                                       start_date,
                                       end_date,
                                       atmosphere_tracers = NamedTuple(),
                                       climatology_cycle = Carbonanigans.climatology_period(Carbonanigans.forcing_period(MultiYearJRA55(), start_date, end_date)))

    check_era5_dates(start_date, end_date)

    arch       = architecture(grid)
    dir        = era5_directory()
    window     = era5_window()
    correction = era5_correction_file()
    dataset    = ERA5YearlySingleLevel()

    # the temperature and humidity must be at 10 m beside the 10 m winds. This field is the mark of the ERA5 changes
    # (NumericalEarth jsw/omip-bgc-era5); a NumericalEarth without it would take `pressure` and `scalar_layer_height`
    # for keywords of the series, read the surface pressure, hold the humidity of every hour of the run in memory
    # and take all the precipitation as rain
    :scalar_layer_height in fieldnames(NumericalEarth.Atmospheres.PrescribedAtmosphere) ||
        error("this NumericalEarth has no `scalar_layer_height`: the ERA5 stage needs the ERA5 changes of its jsw/omip-bgc-era5 branch")

    # NumericalEarth would otherwise ask the CDS for any missing year
    era5_files    = [joinpath(dir, "$(variable)_$(file_year).nc") for file_year in year(start_date):year(end_date - Hour(1)) for variable in era5_file_variables]
    missing_files = filter(!isfile, era5_files)
    isempty(missing_files) || error("$(length(missing_files)) ERA5 files are missing from $dir, e.g. $(first(missing_files))")

    isfile(correction) || error("no ERA5 → JRA55-do correction file $correction (OAEMIP's scripts/era5_jra55_correction.jl with PERIOD=2000-2019 makes it)")

    # ERA5 is read from the first hour of the run to the last before `end_date`, so no file of `end_date`'s year is needed
    era5_end_date = end_date - Hour(1)
    last_record   = era5_last_record(; start_date, end_date)
    held          = seconds_between(last_record, end_date)

    @info "ERA5 stage: ERA5 from $dir, hourly from $start_date (the clock's zero) to $last_record, not cycled: " *
          "interpolated between its records and held for the $(prettytime(held)) from the last to $end_date " *
          "(30 minutes more for the hourly means of the precipitation and radiation)"

    last_record < era5_end_date &&
        @warn "NumericalEarth lists ERA5 only to $last_record, not to $era5_end_date: a run to $end_date is forced " *
              "with that record held over its last $(prettytime(held)). Stop the run at $last_record, or extend the " *
              "dataset's dates, for it not to be"

    atmosphere = ERA5PrescribedAtmosphere(arch;
                                          dataset,
                                          dir,
                                          start_date,
                                          end_date = era5_end_date,
                                          pressure = :mean_sea_level_pressure,
                                          surface_layer_height = 10, # winds
                                          scalar_layer_height = 10,  # temperature and humidity, corrected onto JRA55-do's 10 m
                                          tracers = atmosphere_tracers,
                                          time_indexing = Clamp(),
                                          time_indices_in_memory = window,
                                          prefetch = true) # the series read from file; humidity and rain are derived from their windows

    # as `forced_ocean_simulation`'s JRA55 radiation: ocean albedo 0.06, the sea ice's from its thickness, snow and surface
    build_radiation(sea_ice_albedo) = ERA5PrescribedRadiation(arch;
                                                              dataset,
                                                              dir,
                                                              start_date,
                                                              end_date = era5_end_date,
                                                              time_indexing = Clamp(),
                                                              time_indices_in_memory = window,
                                                              prefetch = true,
                                                              ocean_surface   = SurfaceRadiationProperties(0.06, 1.00),
                                                              sea_ice_surface = SurfaceRadiationProperties(sea_ice_albedo, 1.0))

    # the correction onto JRA55-do's monthly climatology: monthly records dated in the year of the clock's zero,
    # cycling every `climatology_cycle` as the other climatologies, in phase with the calendar. They are read onto
    # the exchange grid when `forced_ocean_simulation` builds the interfaces, which logs each one's range
    correction_year = year(start_date)

    @info "ERA5 corrected with $correction: temperature and humidity taken as 10 m; the correction dated $correction_year, " *
          "cycling every $(climatology_cycle / 86400) days"

    atmosphere_correction = ERA5AtmosphereCorrection(correction; year = correction_year, climatology_cycle)
    radiation_correction  = ERA5RadiationCorrection(correction; year = correction_year, climatology_cycle)

    return (; atmosphere, build_radiation, atmosphere_correction, radiation_correction)
end
