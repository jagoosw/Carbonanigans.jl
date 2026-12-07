# The ERA5 → JRA55-do correction of scripts/era5_jra55_correction.jl applied in the model, as NumericalEarth
# post-regrid corrections (`correct_state!`, phase 1.5 of each time step, after the ERA5 fields are interpolated onto
# the exchange grid and before any flux is computed):
#
#   atmosphere_correction = ERA5AtmosphereCorrection(path; year, climatology_cycle)
#       adds temperature_offset (K) to the air temperature and multiplies the specific humidity by
#       specific_humidity_factor
#   radiation_correction  = ERA5RadiationCorrection(path; year, climatology_cycle)
#       multiplies the downwelling shortwave and longwave by shortwave_factor and longwave_factor
#
# The temperature and humidity are then JRA55-do-like 10 m values: the atmosphere must have scalar_layer_height = 10.
# They apply over the open ocean and the sea ice alike (one exchange state).
#
# The correction file is a DataWrangling dataset (`ERA5JRA55Correction`): a monthly climatology on ERA5's 0.25° grid,
# one record per calendar month, dated in `year` (the forcing cycle's first year, so that model time zero is 1 January
# of it) with calendar-month averaging windows. Each variable is a `FieldTimeSeries(Metadata(...), exchange_grid)`,
# regridded by DataWrangling as any other dataset (no inpainting: the file has values everywhere), all twelve months in
# memory, interpolated in time between the mid-month nodes and cycling with `Cyclical(climatology_cycle)`, as the run's
# other climatologies: `climatology_cycle` is the forcing cycle divided by its whole number of years
# (NumericalOcean.climatology_period), so the correction keeps its phase with the forcing over every cycle.

using NCDatasets
using Dates
using Downloads: Downloads
using KernelAbstractions: @kernel, @index
using Oceananigans: Center, CPU, interior
using Oceananigans.Architectures: architecture
using Oceananigans.Utils: launch!
using Oceananigans.OutputReaders: FieldTimeSeries, Cyclical, update_field_time_series!
using Oceananigans.Units: Time
using NumericalEarth.DataWrangling: DataWrangling, Metadata, Metadatum
using NumericalEarth.EarthSystemModels.InterfaceComputations: interface_kernel_parameters
import NumericalEarth.EarthSystemModels.InterfaceComputations: materialize_correction, correct_state!

#####
##### The correction file as a DataWrangling dataset
#####

struct ERA5JRA55Correction
    path :: String
    year :: Int    # the year the monthly records are dated in
    Nλ   :: Int
    Nφ   :: Int
    west :: Float64 # the western interface of the first longitude
end

function ERA5JRA55Correction(path; year)
    isfile(path) || error("no correction file $path")
    lon, lat = NCDataset(ds -> (Float64.(ds["longitude"][:]), Float64.(ds["latitude"][:])), path)
    issorted(lat) || error("$path: latitude must run south to north")
    return ERA5JRA55Correction(String(path), year, length(lon), length(lat), lon[1] - (lon[2] - lon[1]) / 2)
end

Base.show(io::IO, d::ERA5JRA55Correction) = print(io, "ERA5JRA55Correction(", basename(d.path), ", dated ", d.year, ")")
Base.summary(d::ERA5JRA55Correction) = "ERA5JRA55Correction"

const ERA5JRA55CorrectionMetadata{D} = Metadata{<:ERA5JRA55Correction, D}
const ERA5JRA55CorrectionMetadatum   = Metadatum{<:ERA5JRA55Correction}

const era5_correction_variables = Dict(:temperature_offset => "temperature_offset",
                                       :specific_humidity_factor => "specific_humidity_factor",
                                       :shortwave_factor => "shortwave_factor",
                                       :longwave_factor => "longwave_factor")

DataWrangling.all_dates(d::ERA5JRA55Correction, args...) = DateTime(d.year, 1, 1) : Month(1) : DateTime(d.year, 12, 1)
DataWrangling.available_variables(::ERA5JRA55Correction) = era5_correction_variables
DataWrangling.dataset_variable_name(md::ERA5JRA55CorrectionMetadata) = era5_correction_variables[md.name]
DataWrangling.dataset_location(::ERA5JRA55Correction, name) = (Center, Center, Nothing)
DataWrangling.averaging_window(md::ERA5JRA55CorrectionMetadatum) = DataWrangling.calendar_month_window(md)
DataWrangling.is_three_dimensional(::ERA5JRA55CorrectionMetadata) = false
DataWrangling.longitude_interfaces(md::ERA5JRA55CorrectionMetadata) = (md.dataset.west, md.dataset.west + 360)
DataWrangling.latitude_interfaces(::ERA5JRA55CorrectionMetadata) = (-90, 90)
DataWrangling.metaprefix(::ERA5JRA55CorrectionMetadata) = "ERA5JRA55CorrectionMetadata"
DataWrangling.metaprefix(::ERA5JRA55CorrectionMetadatum) = "ERA5JRA55CorrectionMetadatum"
DataWrangling.default_inpainting(::ERA5JRA55CorrectionMetadata) = nothing
DataWrangling.default_download_directory(d::ERA5JRA55Correction) = dirname(d.path)
DataWrangling.metadata_filename(d::ERA5JRA55Correction, name, date, region) = basename(d.path)
Base.size(d::ERA5JRA55Correction, variable) = (d.Nλ, d.Nφ, 1)
Downloads.download(::ERA5JRA55CorrectionMetadata; kw...) = nothing # a local file

# the calendar month's record; the offset is 0 and the factors 1 where the file has no value
function DataWrangling.retrieve_data(md::ERA5JRA55CorrectionMetadatum)
    name = DataWrangling.dataset_variable_name(md)
    data = NCDataset(md.dataset.path) do ds
        ds[name][:, :, Dates.month(md.dates)]
    end
    neutral = md.name == :temperature_offset ? 0f0 : 1f0
    return [ismissing(x) || isnan(x) ? neutral : Float32(x) for x in data]
end

# the twelve months of `name` on `grid`, all in memory, cycling every `climatology_cycle`
function era5_correction_series(dataset, name, grid, climatology_cycle)
    metadata = Metadata(name; dataset, dir = dirname(dataset.path))
    fts = FieldTimeSeries(metadata, grid; time_indices_in_memory = 12, inpainting = nothing,
                          time_indexing = Cyclical(climatology_cycle))
    @info "ERA5 correction $name on the exchange grid: range $(extrema(Array(interior(fts))))"
    return fts
end

#####
##### The corrections
#####

struct ERA5AtmosphereCorrection{D, FT, S}
    dataset :: D
    climatology_cycle :: FT
    temperature_offset :: S       # nothing until materialized on the exchange grid
    humidity_factor :: S
end

struct ERA5RadiationCorrection{D, FT, S}
    dataset :: D
    climatology_cycle :: FT
    shortwave_factor :: S
    longwave_factor :: S
end

ERA5AtmosphereCorrection(path; year, climatology_cycle) =
    ERA5AtmosphereCorrection(ERA5JRA55Correction(path; year), climatology_cycle, nothing, nothing)
ERA5RadiationCorrection(path; year, climatology_cycle) =
    ERA5RadiationCorrection(ERA5JRA55Correction(path; year), climatology_cycle, nothing, nothing)

materialize_correction(c::ERA5AtmosphereCorrection, grid, component) =
    ERA5AtmosphereCorrection(c.dataset, c.climatology_cycle,
                             era5_correction_series(c.dataset, :temperature_offset, grid, c.climatology_cycle),
                             era5_correction_series(c.dataset, :specific_humidity_factor, grid, c.climatology_cycle))

materialize_correction(c::ERA5RadiationCorrection, grid, component) =
    ERA5RadiationCorrection(c.dataset, c.climatology_cycle,
                            era5_correction_series(c.dataset, :shortwave_factor, grid, c.climatology_cycle),
                            era5_correction_series(c.dataset, :longwave_factor, grid, c.climatology_cycle))

function correct_state!(c::ERA5AtmosphereCorrection, exchanger, grid, coupled_model)
    time = Time(coupled_model.clock.time)
    update_field_time_series!(c.temperature_offset, time)
    update_field_time_series!(c.humidity_factor, time)
    state = exchanger.state
    launch!(architecture(grid), grid, interface_kernel_parameters(grid), _correct_atmosphere!,
            state.T, state.q, c.temperature_offset, c.humidity_factor, time)
    return nothing
end

function correct_state!(c::ERA5RadiationCorrection, exchanger, grid, coupled_model)
    time = Time(coupled_model.clock.time)
    update_field_time_series!(c.shortwave_factor, time)
    update_field_time_series!(c.longwave_factor, time)
    state = exchanger.state
    launch!(architecture(grid), grid, interface_kernel_parameters(grid), _correct_radiation!,
            state.ℐꜜˢʷ, state.ℐꜜˡʷ, c.shortwave_factor, c.longwave_factor, time)
    return nothing
end

@kernel function _correct_atmosphere!(T, q, ΔT, Fq, time)
    i, j = @index(Global, NTuple)
    @inbounds begin
        T[i, j, 1] += ΔT[i, j, 1, time]
        q[i, j, 1] *= Fq[i, j, 1, time]
    end
end

@kernel function _correct_radiation!(ℐˢʷ, ℐˡʷ, Fˢʷ, Fˡʷ, time)
    i, j = @index(Global, NTuple)
    @inbounds begin
        ℐˢʷ[i, j, 1] *= Fˢʷ[i, j, 1, time]
        ℐˡʷ[i, j, 1] *= Fˡʷ[i, j, 1, time]
    end
end
