using Dates: Dates, DateTime, Month
using Downloads: Downloads
using NCDatasets: NCDataset

using Oceananigans.Fields: Center
using Oceananigans.OutputReaders: FieldTimeSeries

using NumericalEarth.DataWrangling: DataWrangling, Metadata, Metadatum, metadata_path

#####
##### The CESM2 CMIP6 aerosol deposition (dust and black carbon) as a DataWrangling dataset, for the atmospheric
##### iron as CESM2's ocean-only MARBL runs take it (notes/aerosol_deposition_download.md): the CESM2-WACCM ensemble
##### mean, monthly, 1849–2015, on CAM's 0.9° × 1.25° grid (288 × 192, latitude centres at −90 … 90 every 180/191°,
##### longitude 0 … 358.75), in kg m⁻² s⁻¹, dust in four size bins (`DSTX01`–`DSTX04`, wet `WD` and dry `DD`).
#####
##### POP2-CESM computes the iron from it (`iron_flux_source = 'driver-derived'`, ecosys_forcing_mod.F90) with a
##### bioavailable fraction that falls as the coarse share of the dust rises, from up to ~20 % for fine, remote dust
##### to its offset near the sources:
#####
#####     r = coarse / fine,   f = offset + (threshold − r) / slope   if r < threshold,   offset otherwise
#####     iron = f × iron_fraction × (fine + coarse) + black_carbon_bioavailable_fraction × iron_to_black_carbon × BC
#####
##### fine = `DSTX01`, coarse = `DSTX02`–`DSTX04`, BC = `BCPHIDRY + BCPHODRY + BCDEPWET`, with POP's ocean-only
##### (`ocn_coupling = "partial"`) defaults (namelist_defaults_pop.xml). MARBL adds this iron to the top cell
##### (marbl_surface_flux_mod.F90); the deposited dust also dissolves through the column (`dust%remin × dust_to_Fe`,
##### marbl_interior_tendency_mod.F90), as `IronDustDeposition` does with `:dust`.
#####
##### Months outside the file's years take the nearest year's (1849 before it, 2015 after it, as MARBL's
##### `gen_cesm2_omip_presaero.ipynb` extends it), so `all_dates` runs from 1600 to 2100. The pole rows (cell centres
##### at ±90°) are dropped, leaving a regular grid of 190 latitudes whose cells end half a spacing short of the poles.
#####

"""
    CESMAerosolDeposition(; filename = "aerosoldep_WACCM.ensmean_monthly_hist_1849-2015_0.9x1.25_CMIP6_c180926.nc",
                          dust_ratio_threshold = 69.00594, bioavailable_fraction_offset = 0.0146756,
                          dust_ratio_slope = 366.314, iron_fraction = 0.035,
                          black_carbon_bioavailable_fraction = 0.06, iron_to_black_carbon = 1.0)

The CESM2 CMIP6 aerosol deposition in `filename` (in `joinpath(Carbonanigans.bgc_dir[], "aerosol_deposition")`
unless `dir` is given to `Metadata`), with the variables

- `:dust`: the total dust deposition (kg m⁻² s⁻¹), for `IronDustDeposition` and the scavenging particle mass,
- `:iron_flux`: POP2-CESM's bioavailable iron deposition (mmol Fe m⁻² s⁻¹, positive into the ocean) from the dust's
  size split and the black carbon, with POP's ocean-only parameters (the keyword arguments).
"""
struct CESMAerosolDeposition{FT}
                              filename :: String
                  dust_ratio_threshold :: FT
          bioavailable_fraction_offset :: FT
                      dust_ratio_slope :: FT
                         iron_fraction :: FT
    black_carbon_bioavailable_fraction :: FT
                  iron_to_black_carbon :: FT
end

CESMAerosolDeposition(; filename = "aerosoldep_WACCM.ensmean_monthly_hist_1849-2015_0.9x1.25_CMIP6_c180926.nc",
                      dust_ratio_threshold = 69.00594, bioavailable_fraction_offset = 0.0146756,
                      dust_ratio_slope = 366.314, iron_fraction = 0.035,
                      black_carbon_bioavailable_fraction = 0.06, iron_to_black_carbon = 1.0) =
    CESMAerosolDeposition(filename, Float64(dust_ratio_threshold), Float64(bioavailable_fraction_offset),
                          Float64(dust_ratio_slope), Float64(iron_fraction),
                          Float64(black_carbon_bioavailable_fraction), Float64(iron_to_black_carbon))

Base.show(io::IO, dataset::CESMAerosolDeposition) = print(io, "CESMAerosolDeposition from ", dataset.filename)

const CESMAerosolMetadata{D} = Metadata{<:CESMAerosolDeposition, D}
const CESMAerosolMetadatum   = Metadatum{<:CESMAerosolDeposition}

const CESM_AEROSOL_VARIABLES = Dict(:dust => "dust", :iron_flux => "iron_flux")

const CESM_fine_dust   = ("DSTX01WD", "DSTX01DD")
const CESM_coarse_dust = ("DSTX02WD", "DSTX02DD", "DSTX03WD", "DSTX03DD", "DSTX04WD", "DSTX04DD")
const CESM_black_carbon = ("BCPHIDRY", "BCPHODRY", "BCDEPWET")

const CESM_latitude_spacing = 180 / 191 # degrees, between the file's latitude centres

DataWrangling.default_download_directory(::CESMAerosolDeposition) = joinpath(Carbonanigans.bgc_dir[], "aerosol_deposition")

DataWrangling.all_dates(::CESMAerosolDeposition, args...) = DateTime(1600, 1, 1) : Month(1) : DateTime(2100, 12, 1)
DataWrangling.averaging_window(metadatum::CESMAerosolMetadatum) = DataWrangling.calendar_month_window(metadatum)

DataWrangling.metadata_filename(dataset::CESMAerosolDeposition, name, date, region) = dataset.filename

DataWrangling.available_variables(::CESMAerosolDeposition) = CESM_AEROSOL_VARIABLES
DataWrangling.dataset_variable_name(metadata::CESMAerosolMetadata) = CESM_AEROSOL_VARIABLES[metadata.name]
DataWrangling.is_three_dimensional(::CESMAerosolMetadata) = false
DataWrangling.dataset_location(::CESMAerosolDeposition, name) = (Center, Center, Nothing)

DataWrangling.longitude_interfaces(::CESMAerosolDeposition) = (-0.625, 359.375)
DataWrangling.latitude_interfaces(::CESMAerosolDeposition) = (-90 + CESM_latitude_spacing / 2, 90 - CESM_latitude_spacing / 2)
DataWrangling.longitude_name(::CESMAerosolMetadata) = "lon"
DataWrangling.latitude_name(::CESMAerosolMetadata) = "lat"

DataWrangling.metaprefix(::CESMAerosolMetadata) = "CESMAerosolMetadata"
DataWrangling.metaprefix(::CESMAerosolMetadatum) = "CESMAerosolMetadatum"

DataWrangling.default_inpainting(::CESMAerosolMetadata) = nothing

Base.size(::CESMAerosolDeposition, variable) = (288, 190, 1)

# NCAR's copy of the CESM input data (GDEX dataset d651077), 6.2 GB for the default file
const CESM_AEROSOL_URL = "https://tds.gdex.ucar.edu/thredds/fileServer/files/d651077/cesmdata/inputdata/atm/cam/chem/trop_mozart_aero/aero/"

function Downloads.download(metadata::CESMAerosolMetadata; kwargs...)
    path = metadata_path(first(metadata))

    if !isfile(path)
        mkpath(dirname(path))
        @info "Downloading CESM2's CMIP6 aerosol deposition (6.2 GB) to $path..."
        Downloads.download(CESM_AEROSOL_URL * basename(path), path; kwargs...)
    end

    return path
end

function DataWrangling.retrieve_data(metadatum::CESMAerosolMetadatum)
    dataset = metadatum.dataset

    data = NCDataset(metadata_path(metadatum)) do ds
        times = ds["time"][:]
        years = Dates.year.(times)
        year = clamp(Dates.year(metadatum.dates), minimum(years), maximum(years))
        n = findfirst(t -> Dates.year(t) == year && Dates.month(t) == Dates.month(metadatum.dates), times)

        # rows 2:191 leave out the pole rows
        fine   = sum(Float64.(ds[name][:, 2:191, n]) for name in CESM_fine_dust)
        coarse = sum(Float64.(ds[name][:, 2:191, n]) for name in CESM_coarse_dust)

        if metadatum.name == :dust
            fine .+ coarse
        else
            black_carbon = sum(Float64.(ds[name][:, 2:191, n]) for name in CESM_black_carbon)

            threshold = dataset.dust_ratio_threshold
            bioavailable_fraction = [c < threshold * f ? dataset.bioavailable_fraction_offset + (threshold - c / f) / dataset.dust_ratio_slope :
                                                         dataset.bioavailable_fraction_offset
                                     for (f, c) in zip(fine, coarse)]

            iron = @. bioavailable_fraction * dataset.iron_fraction * (fine + coarse) +
                      dataset.black_carbon_bioavailable_fraction * dataset.iron_to_black_carbon * black_carbon # kg Fe m⁻² s⁻¹

            iron ./ 55.845e-6 # mmol Fe m⁻² s⁻¹
        end
    end

    return Float32.(data)
end

"""
    CESMDeposition(grid, name; year = 1849, dates = <the twelve months of year>,
                   time_indices_in_memory = min(length(dates), 12),
                   dataset = CESMAerosolDeposition(), dir = nothing, kw...)

The CESM2 CMIP6 aerosol deposition's `name` (`:dust` or `:iron_flux`, see [`CESMAerosolDeposition`](@ref)) over the
monthly `dates` as a `FieldTimeSeries` on `grid`, its time 0 at the first date (the model's clock must start there).
`kw` go to `FieldTimeSeries` (e.g. `time_indexing`).

By default the twelve months of `year`, all in memory, to repeat with `time_indexing = Cyclical(...)`: 1849 is the
preindustrial year (CESM2's ocean-only runs repeat it before 1849). For a transient run give the run's months and
`time_indexing = Clamp()` (`Linear()` refuses the half months before the first and after the last month's
mid-point; `Clamp` holds them), e.g. `dates = DateTime(1850, 1, 1) : Month(1) : DateTime(2020, 12, 1)`: twelve months
are held in memory at a time and reloaded as the clock moves on; months after 2015 are 2015's.
"""
function CESMDeposition(grid, name; year = 1849,
                        dates = DateTime(year, 1, 1) : Month(1) : DateTime(year, 12, 1),
                        time_indices_in_memory = min(length(dates), 12),
                        dataset = CESMAerosolDeposition(), dir = nothing, kw...)

    metadata = isnothing(dir) ? Metadata(name; dataset, dates) : Metadata(name; dataset, dates, dir)
    return FieldTimeSeries(metadata, grid; time_indices_in_memory, kw...)
end
