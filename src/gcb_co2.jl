# The Global Carbon Budget atmospheric CO₂ record, for transient historical runs

using Dates: Dates, DateTime, Month

using Oceananigans.Architectures: AbstractArchitecture, CPU
using Oceananigans.Fields: interior
using Oceananigans.Grids: RectilinearGrid, Flat
using Oceananigans.OutputReaders: FieldTimeSeries, Clamp

#####
##### Reading the text file
#####

const GCB_CO2_COLUMNS = (deseasonalised = 4, with_seasonal_cycle = 5)

"The monthly record in this repository (data/gcb_atmospheric_co2, with a note of its sources)"
const gcb_co2_record = joinpath(@__DIR__, "..", "data", "gcb_atmospheric_co2", "gcb_co2_reconstructed_monthly.txt")

"""
    read_gcb_co2(path, column = :deseasonalised)

Return the `(months, values)` of the reconstructed Global Carbon Budget atmospheric CO₂ record
at `path`: `months` are the first day of each month (`DateTime`) and `values` the dry-air mole
fraction in ppm of `column` (`:deseasonalised` or `:with_seasonal_cycle`), `NaN` where the
column has no value.

The file is whitespace-separated text with the columns `year month decimal_year deseasonalised
with_seasonal_cycle`; lines starting with `#` are comments.
"""
function read_gcb_co2(path, column = :deseasonalised)
    haskey(GCB_CO2_COLUMNS, column) ||
        throw(ArgumentError("GCBCO₂ has no column :$column: choose one of $(keys(GCB_CO2_COLUMNS))"))

    isfile(path) || throw(ArgumentError("The GCB atmospheric CO₂ record was not found at $path"))

    column_index = GCB_CO2_COLUMNS[column]

    months = DateTime[]
    values = Float64[]

    for (number, line) in enumerate(eachline(path))
        stripped = strip(line)
        (isempty(stripped) || startswith(stripped, '#')) && continue

        entries = split(stripped)

        length(entries) ≥ 5 ||
            throw(ArgumentError("Line $number of $path has $(length(entries)) columns where 5 " *
                                "(year month decimal_year deseasonalised with_seasonal_cycle) are expected"))

        push!(months, DateTime(parse(Int, entries[1]), parse(Int, entries[2]), 1))
        push!(values, parse(Float64, entries[column_index]))
    end

    isempty(months) && throw(ArgumentError("No data lines in $path"))

    return months, values
end

#####
##### The time series
#####

"""
    GCBCO₂(architecture = CPU();
           path = NumericalOcean.gcb_co2_record,
           start_date,
           end_date,
           column = :deseasonalised,
           FT = Float64)

Read the reconstructed Global Carbon Budget atmospheric CO₂ record at `path` and return the
atmospheric CO₂ dry-air mole fraction (ppm) as a `FieldTimeSeries` located at
`(Nothing, Nothing, Nothing)` — a single value per time, uniform in space — on a
`Flat, Flat, Flat` grid, for a transient historical run from `start_date` to `end_date`.
Give it to a prescribed atmosphere and sample it like any other `FieldTimeSeries`:

```julia
using Dates, Oceananigans

xCO₂ = GCBCO₂(arch; path = "gcb_co2_reconstructed_monthly.txt",
              start_date = DateTime(1804, 7, 1), end_date = DateTime(2026, 1, 1))

xCO₂[1, 1, 1, Time(clock.time)] # ppm at the model's current time

tracers = (; pCO₂ = xCO₂) # for the prescribed atmosphere
```

The record is a monthly reconstruction of the global-mean atmospheric xCO₂ which the Global
Carbon Budget gives its ocean models (the TRENDY/GCB input, whose own file is annual), from
January 1750: Joos and Spahni (2008) to 1956, the Scripps Mauna Loa record less 0.235 ppm for
1959--1979, and the NOAA/GML global marine boundary layer mean from 1980. The record to 2025 is
in this repository (`NumericalOcean.gcb_co2_record`, with a note of its sources) and is the
default `path`. Values are **dry-air mole fractions
in ppm** (µmol/mol). They are *not* partial pressures: no sea-level-pressure or water-vapour
correction is applied.

The months used are those from the month containing `start_date` through the month containing
`end_date`. Their samples are placed at evenly spaced mid-month times (`times` is a range, in
seconds since `start_date`): the spacing is the true length of those months divided by their
number, and the first sample is half a spacing after the first day of the first month. This
keeps `times` a range on the GPU, so interpolating the series does not copy it to the host each
time step, and the samples do not drift over the window: the first and the last are each
within 1.3 days of their month's midpoint. Between the ends a sample is at worst 3.6 days from
its month's actual midpoint for any window of up to 160 years in the record (2.1 days for a
window of a year or less), over which the deseasonalised record changes by at most 0.11 ppm
and the one with the seasonal cycle by at most 0.25 ppm.

Time indexing is `Clamp()`, not cyclical: the series is interpolated linearly between the
samples and held at the first sample before the first mid-month and at the last sample after
the last mid-month. With `start_date` on the first day of a month the first half month of the
run therefore has that month's value.

Keyword Arguments
=================

- `path`: the monthly text file of the record. Default: `NumericalOcean.gcb_co2_record`. Lines starting with `#` are comments;
          the columns are `year month decimal_year deseasonalised with_seasonal_cycle`.
- `start_date`: the date corresponding to model time zero (required).
- `end_date`: the end of the run (required). It must be in a later month than `start_date`.
- `column`: `:deseasonalised` (the default; the whole record) or `:with_seasonal_cycle`
            (NOAA's global monthly mean, from 1980 only).
- `FT`: element type of the returned series. Default: `Float64`.
"""
function GCBCO₂(architecture::AbstractArchitecture = CPU();
                path = gcb_co2_record,
                start_date,
                end_date,
                column = :deseasonalised,
                FT = Float64)

    file_months, file_values = read_gcb_co2(path, column)

    first_month = Dates.firstdayofmonth(DateTime(start_date))
    last_month  = Dates.firstdayofmonth(DateTime(end_date))

    last_month > first_month ||
        throw(ArgumentError("GCBCO₂ needs `end_date` ($end_date) in a later month than `start_date` ($start_date)"))

    months = first_month : Month(1) : last_month
    Nt = length(months)

    first_index = findfirst(==(first_month), file_months)
    last_index  = findfirst(==(last_month),  file_months)

    if isnothing(first_index) || isnothing(last_index)
        throw(ArgumentError("The GCB atmospheric CO₂ record at $path covers " *
                            "$(Dates.format(first(file_months), "yyyy-mm")) to $(Dates.format(last(file_months), "yyyy-mm")), " *
                            "not all of the months $(Dates.format(first_month, "yyyy-mm")) to " *
                            "$(Dates.format(last_month, "yyyy-mm")) which $start_date to $end_date needs"))
    end

    selected_months = file_months[first_index:last_index]
    selected_values = file_values[first_index:last_index]

    # The record has every month once, in order
    selected_months == months ||
        throw(ArgumentError("The GCB atmospheric CO₂ record at $path does not have each month from " *
                            "$(Dates.format(first_month, "yyyy-mm")) to $(Dates.format(last_month, "yyyy-mm")) once and in order"))

    missing_index = findfirst(!isfinite, selected_values)

    if !isnothing(missing_index)
        last_missing = selected_months[findlast(!isfinite, selected_values)]
        throw(ArgumentError("The :$column column of the GCB atmospheric CO₂ record has no value in " *
                            "$(count(!isfinite, selected_values)) of the months from $(Dates.format(first_month, "yyyy-mm")) to " *
                            "$(Dates.format(last_month, "yyyy-mm")) (the first $(Dates.format(selected_months[missing_index], "yyyy-mm")), " *
                            "the last $(Dates.format(last_missing, "yyyy-mm")))" *
                            (column == :with_seasonal_cycle ? ": it starts in 1980, use `column = :deseasonalised` before" : "")))
    end

    seconds_between(earlier, later) = Dates.value(Dates.Millisecond(later - earlier)) / 1000

    # Evenly spaced mid-months: the months' true length divided by their number
    window_length = seconds_between(first_month, last_month + Month(1))

    Δt = convert(FT, window_length / Nt)
    t₀ = convert(FT, seconds_between(DateTime(start_date), first_month) + window_length / 2Nt)
    times = range(t₀; step = Δt, length = Nt)

    grid = RectilinearGrid(architecture, FT; size = (), topology = (Flat, Flat, Flat))

    xCO₂ = FieldTimeSeries{Nothing, Nothing, Nothing}(grid, times; time_indexing = Clamp())

    copyto!(interior(xCO₂), reshape(convert(Vector{FT}, selected_values), 1, 1, 1, :))

    return xCO₂
end
