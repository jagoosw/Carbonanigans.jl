module Carbonanigans

export auto_config_directories!,
       ORCA1, ORCA025, ORCA12,
       forced_ocean_simulation,
       MaunaLoaCO₂, GCBCO₂,
       PrescribedChlorophyllAttenuation,
       seawifs_chlorophyll_climatology,
       GaussianInjection, GaussianInjectionLowMemory,
       omip_diagnostics!, oaemip_diagnostics!, checkpointer!,
       add_output_writer!, flush_output!,
       AsyncJLD2Writer, FlushAsyncOutput, prepare_output_for_pickup!,
       pickup_restart!, NormalizeTotalWater,
       transient_river_fluxes, default_land, default_river_fluxes, default_iron_forcing, default_neritic_sink,
       LoopedRecordTime, ERA5JRA55Correction, ERA5AtmosphereCorrection, ERA5RadiationCorrection,
       oaemip_biogeochemistry,
       BurialSediment, sediment_diagnostics, sediment_diagnostics!, SedimentBurialTuning,
       NeriticCalciteSink, set_neritic_sink!, neritic_sink_fluxes,
       MARBLDissolutionLength,
       sediment_iron_forcing,
       DustBallastedScavenging,
       CESMAerosolDeposition, CESMDeposition, SurfaceIronFlux

using Dates
using DocStringExtensions
using NumericalEarth
using OceanBioME
using Oceananigans

const on_bouchet = isdir("/nfs/roberts/pi/pi_ey239")
const forcing_dir = Ref(on_bouchet ? "/nfs/roberts/pi/pi_ey239/js5256/OAEMIP/data/forcing_data" : "data/forcing_data")
const restoring_dir = Ref(on_bouchet ? "/nfs/roberts/pi/pi_ey239/js5256/OAEMIP/data/climatology" : "data/climatology")
const staging_dir = Ref(on_bouchet ? joinpath("/tmp", "jra55_" * get(ENV, "SLURM_JOB_ID", string(getpid()))) : "data/staging")
const bgc_dir = Ref(on_bouchet ? "/nfs/roberts/pi/pi_ey239/js5256/OAEMIP/data" : "data")
const output_dir = Ref(on_bouchet ? (joinpath("/nfs/roberts/pi/pi_ey239/", get(ENV, "USER", "no_user_this_should_error_as_long_as_no_one_makes_this_folder"), "output")) :
                                    "data/output")

include("forcing_cycles.jl")
include("data_management.jl")
include("forcing_data_record.jl")
include("grids.jl")
include("defaults.jl")
include("unified_bgc.jl")
include("river_input.jl")
include("transient_rivers.jl")
include("chlorophyll_climatology.jl")
include("interpolated_iron_dust.jl")
include("biogeochemistry.jl")
include("light_attenuation.jl")
include("mauna_loa.jl")
include("gcb_co2.jl")
include("alkalinity_injection.jl")
include("total_water_normalization.jl")
include("salinity_restoring.jl")
include("construct_model.jl")
include("async_output_writers.jl")
include("diagnostics.jl")
include("pickup_output.jl")
include("restart.jl")
include("looped_record_time.jl")
include("era5_monthly_correction.jl")
include("teos10_pressure.jl")
include("sediment.jl")
include("neritic_sink.jl")
include("sediment_tuning.jl")
include("sediment_iron.jl")
include("dust_scavenging.jl")
include("cesm_aerosol_deposition.jl")
include("surface_iron_flux.jl")
include("dissolution_length.jl")
include("sediment_diagnostics.jl")
include("forcing_defaults.jl")

function __init__()
    auto_config_directories!()
    @info "Setup directories. Forcing: $(forcing_dir[]), restoring: $(restoring_dir[]), output: $(output_dir[])."
end

end # module Carbonanigans
