using Oceananigans.Units
using WorldOceanAtlasTools
using ClimaOcean: biharmonic_viscosity, convert_to_teos10!, convert_to_absolute_salinity!, host_grid, OMIPProgress
using Oceananigans.TurbulenceClosures: TriadIsopycnalSkewSymmetricDiffusivity
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.OutputReaders: Cyclical
using OceanBioME.Models.GasExchangeModel.ScaledGasTransferVelocity: JRA55
using ClimaSeaIce: IncrementalRemapping
using Oceananigans.Architectures: architecture
using Oceananigans.TurbulenceClosures.TKEBasedVerticalDiffusivities: CATKEMixingLength
using NumericalEarth.DataWrangling.SeaWiFS: SeaWiFSMonthly
using NumericalEarth.DataWrangling.WOA: WOAClimatology
using NumericalEarth.DataWrangling: SurfaceFluxRestoring, ConservativeSurfaceFluxRestoring, ConservativeSurfaceFluxRestoringCallback
using Oceananigans.Operators: Δzᶜᶜᶜ
using NumericalEarth.EarthSystemModels.InterfaceComputations: COARELogarithmicSimilarityProfile, ConvectiveGustiness,
                                                              WindDependentWaveFormulation, TemperatureDependentAirViscosity,
                                                              atmosphere_sea_ice_stability_functions,
                                                              ImpureSaturationSpecificHumidity, AtmosphericThermodynamics,
                                                              ThreeEquationHeatFlux, MomentumBasedFrictionVelocity,
                                                              ZeroHeatContentMeltwater, GillSaturationEnhancement,
                                                              LargeYeagerTransferCoefficients

"""
$(TYPEDSIGNATURES)

Build a JRA55-forced ocean--sea-ice `Simulation` on `grid`,
optionally carrying `biogeochemistry` with OAEMIP's initial conditions, rivers and iron sources.
Extra passive `tracers` are added to `(:T, :S)`, and with `age_tracer = true` an ideal age, `age` (s), relaxed to
zero in the surface cell.

The defaults are the configuration of the OAEMIP historical runs' preindustrial spin-up. With a `biogeochemistry`
(e.g. [`oaemip_biogeochemistry`](@ref)) its tracers are given

- `river_fluxes`: the mean loads of 1901--1910 of the corrected RivR2O files ([`default_river_fluxes`](@ref)), with
  the `neritic_sink` added to them (a `NeriticCalciteSink` with the rivers' alkalinity's pattern, 7.467 Tmol CaCO₃
  yr⁻¹ by default; `nothing` for none);
- `iron_forcing`: CESM2's aerosol deposition of 1849 and the sedimentary iron source ([`default_iron_forcing`](@ref)),
  if it has `Fe`;
- initial conditions from the BGCInit climatology, and a ligand tracer `Lig`, if it has one, 3 × `Fe`.

A `forcing` for a tracer replaces the default one for it.

`time_indexing` is that of the JRA55-do land, atmosphere and radiation: `Cyclical(forcing_cycle)` by default, or
`Clamp()` to read the record once at its dates. Another `atmosphere` can be given as it is; a `radiation` which
needs the sea ice's albedo as `build_radiation`, a function of the `SeaIceAlbedo` this builds.
`boundary_conditions` are passed to `ocean_simulation`, which merges them side by side with its defaults; an
`immersed` condition for `u` or `v` replaces the default one whole, so it must carry the bottom drag too. A `coriolis`
replaces `ocean_simulation`'s default (`nothing` keeps it), e.g. `HydrostaticSphericalCoriolis(scheme =
ConsistentAreaEnstrophyConserving())` with `ORCA1(arch; immersed_bottom = PartialCellBottom)`.

Model time zero is `start_date`. The JRA55 forcing cycles every `forcing_cycle` seconds (see [`forcing_period`](@ref):
21915 days for 1958--2018, 365 for repeat-year forcing) and the climatologies (WOA salinity, SeaWiFS chlorophyll,
iron dust) every `climatology_cycle` (see [`climatology_period`](@ref): 365.25 days, or 365), so all stay in phase
with each other and the calendar from cycle to cycle, the climatologies to within 0.75 days. Cycle any
`atmosphere_tracers` the same way, e.g. `MaunaLoaCO₂(arch; dates, start_date, period = forcing_cycle)`.

Every `progress_frequency` iterations (`nothing` for never) the time, extrema of the state and wall time per step are
logged, followed by a `PROBE` line of memory and GC use (unless `ENV["OMIP_PROBE"] = "0"`). Its reductions synchronise
the GPU, so keep it infrequent.
"""
function forced_ocean_simulation(grid; 
                                 arch = architecture(grid),
                                 backend_size = 50,
                                 start_date = DateTime(1958, 1, 1),
                                 end_date = DateTime(2018, 1, 1),
                                 atmosphere_tracers = NamedTuple(),
                                 staging = false,
                                 jra55_dataset = MultiYearJRA55(),
                                 jra55_dir = staging ? stage_jra55!(jra55_dataset) : forcing_dir[],
                                 forcing_cycle = forcing_period(jra55_dataset, start_date, end_date),
                                 climatology_cycle = climatology_period(forcing_cycle),
                                 time_indexing = Cyclical(forcing_cycle),
                                 land = default_land(grid; jra55_dataset, jra55_dir, start_date, end_date, forcing_cycle, time_indexing, backend_size),
                                 eddy_closure = default_eddy_closure(grid),
                                 background_diffusivity = default_background_diffusivity(grid),
                                 vertical_closure = CATKEVerticalDiffusivity(VerticallyImplicitTimeDiscretization(); 
                                                                             mixing_length = CATKEMixingLength(Cᵇ = 0.01), 
                                                                             maximum_viscosity = 3, 
                                                                             maximum_tracer_diffusivity = 3, 
                                                                             maximum_tke_diffusivity = 3, 
                                                                             negative_tke_damping_time_scale = 10),
                                 horizontal_viscosity = grid isa ORCA1GRID ? 
                                                        HorizontalScalarBiharmonicDiffusivity(ν = biharmonic_viscosity, discrete_form = true, parameters = 50days) :
                                                        nothing,
                                 closures = (vertical_closure, eddy_closure, horizontal_viscosity, background_diffusivity),
                                 salt_restoring = salinity_surface_restoring(grid, WOAMonthly(); 
                                                                             restoring_dir = restoring_dir[], 
                                                                             piston_velocity = 0.254,
                                                                             time_indexing = Cyclical(climatology_cycle)),
                                 chlorophyll = seawifs_chlorophyll_climatology(grid; climatology_cycle),
                                 radiative_forcing = TwoColorRadiation(grid; chlorophyll),
                                 time_discretization = AdaptiveVerticallyImplicitDiscretization(cfl = default_advection_cfl(grid)),
                                 momentum_advection = default_momentum_advection(grid, time_discretization),
                                 biogeochemistry = nothing,
                                 age_tracer = false,
                                 tracers = nothing,
                                 passive_tracers = (something(tracers, ())..., (age_tracer ? (:age,) : ())...),
                                 forcing = NamedTuple(),
                                 boundary_conditions = NamedTuple(),
                                 coriolis = nothing,
                                 river_fluxes = default_river_fluxes(grid, biogeochemistry; land),
                                 neritic_sink = default_neritic_sink(grid, river_fluxes),
                                 iron_forcing = :Fe ∈ required_biogeochemical_tracers(biogeochemistry) ?
                                                default_iron_forcing(grid, biogeochemistry; climatology_cycle) : NamedTuple(),
                                 tracer_advection = tracer_advection_schemes(passive_tracers, biogeochemistry, time_discretization),
                                 ocean = ocean_simulation(grid;
                                                          Δt = 1minutes,
                                                          tracers = (:T, :S, passive_tracers...),
                                                          radiative_forcing,
                                                          momentum_advection,
                                                          tracer_advection,
                                                          materialize_buoyancy_gradients = true,
                                                          free_surface = SplitExplicitFreeSurface(grid; substeps = default_barotropic_substeps(grid)),
                                                          additional_surface_fluxes = merge((; S = salt_restoring), with_neritic_sink(river_fluxes, neritic_sink)),
                                                          closure = filter(!isnothing, closures),
                                                          river_routing = land.river_routing,
                                                          biogeochemistry,
                                                          boundary_conditions,
                                                          (isnothing(coriolis) ? NamedTuple() : (; coriolis))...,
                                                          forcing = merge(iron_forcing, age_tracer ? (; age = age_forcing()) : NamedTuple(), forcing)),

                                 sea_ice_immersed_latitudes = (-50, 35),
                                 sea_ice_grid = build_sea_ice_grid(grid, sea_ice_immersed_latitudes, GridFittedBottom),
                                 sea_ice = sea_ice_simulation(sea_ice_grid, ocean;
                                                              advection = IncrementalRemapping(),
                                                              thickness_categories = 4),
                                 atmosphere = JRA55PrescribedAtmosphere(arch; 
                                                                        dataset = jra55_dataset,
                                                                        tracers = atmosphere_tracers,
                                                                        dir = jra55_dir,
                                                                        start_date,
                                                                        end_date,
                                                                        time_indexing,
                                                                        time_indices_in_memory = backend_size),
                                 sea_ice_albedo = SeaIceAlbedo(sea_ice.model.ice_thickness,
                                                               sea_ice.model.snow_thickness,
                                                               sea_ice.model.snow_thermodynamics.top_surface_temperature),
                                 build_radiation = nothing,
                                 radiation = !isnothing(build_radiation) ? build_radiation(sea_ice_albedo) :
                                             JRA55PrescribedRadiation(arch;
                                                                      dataset = jra55_dataset,
                                                                      dir = jra55_dir,
                                                                      start_date,
                                                                      end_date,
                                                                      time_indices_in_memory = backend_size,
                                                                      time_indexing,
                                                                      prefetch = true,
                                                                      ocean_surface   = SurfaceRadiationProperties(0.06, 1.00),
                                                                      sea_ice_surface = SurfaceRadiationProperties(sea_ice_albedo, 1.0)),
                                 atmosphere_correction = nothing,
                                 radiation_correction = nothing,
                                 biogeochemistry_interface_kwargs = (; base_transfer_velocity = JRA55()),
                                 similarity_form = COARELogarithmicSimilarityProfile(),
                                 atmosphere_ocean_fluxes = CoefficientBasedFluxes(transfer_coefficients = LargeYeagerTransferCoefficients(),
                                                                                  solver_stop_criteria = FixedIterations(5)),
                                 atmosphere_sea_ice_fluxes = SimilarityTheoryFluxes(; stability_functions = atmosphere_sea_ice_stability_functions(),
                                                                                      similarity_form,
                                                                                      subgrid_velocities = ConvectiveGustiness(minimum_gustiness = 0.2),
                                                                                      momentum_roughness_length = 5e-4,
                                                                                      temperature_roughness_length = 5e-5,
                                                                                      water_vapor_roughness_length = 5e-5),
                                 sea_ice_ocean_heat_flux = ThreeEquationHeatFlux(sea_ice; heat_transfer_coefficient = 0.0057,
                                                                                          friction_velocity = MomentumBasedFrictionVelocity()),
                                 ice_meltwater_enthalpy = ZeroHeatContentMeltwater(),
                                 saturation_enhancement = GillSaturationEnhancement(),
                                 humidity = (ocean = ImpureSaturationSpecificHumidity(AtmosphericThermodynamics.Liquid(), 0.98; saturation_enhancement),
                                             sea_ice = ImpureSaturationSpecificHumidity(AtmosphericThermodynamics.Ice(); saturation_enhancement)),
                                 interfaces = ComponentInterfaces(atmosphere, ocean, sea_ice; radiation, land,
                                                                  atmosphere_ocean_fluxes,
                                                                  atmosphere_sea_ice_fluxes,
                                                                  sea_ice_ocean_heat_flux,
                                                                  ice_meltwater_enthalpy,
                                                                  atmosphere_ocean_interface_specific_humidity = humidity.ocean,
                                                                  atmosphere_sea_ice_interface_specific_humidity = humidity.sea_ice,
                                                                  exchanger_correction = atmosphere_correction, radiation_correction,
                                                                  biogeochemistry_interface_kwargs),
                                 Δt = default_Δt(grid),
                                 stop_time = 5 * 21915days,
                                 progress_frequency = 100,
                                 T_and_S_initialisation_dataset = WOAAnnual(),
                                 initialise_bgc = true)

    if T_and_S_initialisation_dataset isa WOAClimatology
        T_init = Field(Metadatum(:temperature; dir = restoring_dir[], dataset = T_and_S_initialisation_dataset), grid)
        S_init = Field(Metadatum(:salinity;    dir = restoring_dir[], dataset = T_and_S_initialisation_dataset), grid)
        convert_to_teos10!(T_init, S_init)
        set!(ocean.model, T=T_init, S=S_init)
    elseif !isnothing(T_and_S_initialisation_dataset)
        @warn "Initial temperature and salinity from $(nameof(typeof(T_and_S_initialisation_dataset))) are set without conversion, " *
              "but the model uses TEOS-10 Conservative Temperature and Absolute Salinity (only WOA datasets are converted automatically)"
        set!(ocean.model, T = Metadatum(:temperature; dir = restoring_dir[], dataset = T_and_S_initialisation_dataset),
                          S = Metadatum(:salinity; dir = restoring_dir[], dataset = T_and_S_initialisation_dataset))
    end

    if !isnothing(biogeochemistry) && initialise_bgc
        for tracer in required_biogeochemical_tracers(ocean.model.biogeochemistry)
            tracer ∈ (:T, :S) && continue
            if haskey(BGC_INIT_TRACERS, replicated_tracer(tracer))
                set!(ocean.model.tracers[tracer], 
                     Metadatum(BGC_INIT_TRACERS[replicated_tracer(tracer)]; 
                               dataset = BGCInitClimatology(), 
                               date = start_date))
            elseif tracer != :Lig
                @warn "BGCInitClimatology has no initial condition for $tracer"
            end
        end

        # BGCInit has no ligand: 3 × Fe, as roms-tools fills a missing MARBL `Lig`
        haskey(ocean.model.tracers, :Lig) && set!(ocean.model.tracers.Lig, 3 * ocean.model.tracers.Fe)
    end

    set!(sea_ice.model, h = Metadatum(:sea_ice_thickness;     dir = restoring_dir[], dataset = ECCO4Monthly(), date = DateTime(1993, 1, 1)),
                        ℵ = Metadatum(:sea_ice_concentration; dir = restoring_dir[], dataset = ECCO4Monthly(), date = DateTime(1993, 1, 1)))

    model = OceanSeaIceModel(ocean, sea_ice; atmosphere, radiation, land, interfaces)

    simulation = Simulation(model; Δt, stop_time)

    if staging && !(jra55_dataset isa RepeatYearJRA55)
        staging_callback = JRA55DataStagingCallback(; source_dir = forcing_dir[],
                                                      staging_dir = staging_dir[],
                                                      start_date,
                                                      cycle_length = forcing_cycle)
        add_callback!(simulation, staging_callback, TimeInterval(30days))
    end

    add_callback!(simulation, ConservativeSurfaceFluxRestoringCallback(salt_restoring, ocean.model), IterationInterval(1))
    add_callback!(simulation, NormalizeTotalWater(model, Δt, nothing), IterationInterval(1))

    if !isnothing(progress_frequency)
        add_callback!(simulation, OMIPProgress(), IterationInterval(progress_frequency); name = :progress)
    end

    return simulation
end

    
