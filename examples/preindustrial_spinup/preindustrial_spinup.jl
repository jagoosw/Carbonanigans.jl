# The preindustrial spin-up the OAEMIP historical runs start from (examples/historical), from OAEMIP's
# scripts/pi_spinup.jl with its options fixed at the final setup and its imports changed to this package's. The paths
# it names as scripts/..., notes/... and plotting/... are OAEMIP's. In this form it has been parsed, not run.
#
# The OAEMIP biogeochemistry (sweep 23's task 0, the corrected rivers, CaCO₃ buried where the bottom water
# Ω_calcite > 0.8) under the 11-year JRA55-do 1958--1968 loop (4018 days), CESM's 1849 aerosol deposition, the rivers
# of 1901--1910 and an atmospheric CO₂ of 284.32 ppm.
#
# The physics is put back every cycle to the reset state: the checkpoint of the 1958--1968 physics loop whose clock
# reads 12240 days, 6 July 1958 of its fourth cycle, in `reset_dir`. The run starts from that state on 6 July 1958
# (the clock at 186 days) and, 4018 days later and every 4018 days after that, temperature, salinity, velocities,
# free surface, sea ice and turbulent kinetic energy are restored from the same file, so the physics repeats with
# an 11-year period. The biogeochemical tracers, the age tracer, the sediment and the clock are never reset. The
# inventories of PO₄, DIC, alkalinity and O₂ are logged before and after each reset (the restored free surface
# changes the cell thicknesses under them).
#
# Two phases, chosen with PHASE (the only setting), each in its own directory <output_dir>/pi_spinup/<PHASE>:
#
#   PHASE=tuned  10 cycles (110 years). The biogeochemical tracers start from the BGCInit climatology with the model's
#       reference density (<bgc_dir>/bgc_init.nc: the runs' "v5", OAEMIP's scripts/build_bgc_init_constant_density.jl)
#       and the ligand from 3 × Fe. The burial tuning (`SedimentBurialTuning`) solves once a year, from the floor
#       fluxes of the last 11 years, for the organic burial's half saturation (from 1.13 mmol C m⁻² d⁻¹) and the rate
#       of the neritic CaCO₃ sink (from 6.5 Tmol yr⁻¹) that balance the run's own rivers.
#   PHASE=fixed  3 cycles, from 6 July 1958 again, with the biogeochemical state of the latest checkpoint of the tuned
#       run taken at a reset (one is written every cycle) and the reset physics, the tuning off and the burial
#       parameters and the sink fixed at the values in that checkpoint (written to burial_parameters.jld2 in its
#       directory, which later jobs and the historical run read). Its drift is the drift the experiments inherit.
#
# The settings are the final ones of the runs: the rain ratio 0.055 × clamp((T + 2) / 6, 0, 1) / (1 + (2 L)²) (OceanBioME's
# `GrowthDependentRainRatio`), O₂ : P of 170, no O₂ taken by remineralisation at and below 5 mmol m⁻³, the soft CaCO₃
# dissolving over 500 m × MARBL's factors, and the neritic sink. The runs themselves were a chain of branches which
# reached them: the same tuned phase with a rain ratio of 0.0555 for its first 5 cycles and 0.055 for the last 5.
#
# Each job stops itself on a checkpoint 70 hours into its run and the next carries on from the latest checkpoint in
# the phase's directory, appending to the output, so submit the same job again until the phase is done.
#
#   PHASE=tuned julia --project --threads=4 --gcthreads=4,1 examples/preindustrial_spinup/preindustrial_spinup.jl
#   (async output needs ≥ 2 threads)

using NumericalOcean
using NumericalEarth, Oceananigans, OceanBioME, Dates, CUDA
using Oceananigans.Units
using Oceananigans: prognostic_state, restore_prognostic_state!
using Oceananigans.Fields: ConstantField
using Oceananigans.Diagnostics: NaNChecker
using Oceananigans.OutputReaders: Cyclical
using Oceananigans.OutputWriters: load_checkpoint_state
using Oceananigans.TimeSteppers: Clock, update_state!
using Oceananigans.TurbulenceClosures: TriadIsopycnalSkewSymmetricDiffusivity
using Oceananigans.TurbulenceClosures.TKEBasedVerticalDiffusivities: CATKEMixingLength
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using JLD2: ZstdFilter, jldsave, jldopen
using OMIPSimulations: νhb, salinity_surface_restoring
using ClimaSeaIce: IncrementalRemapping, ConductiveFlux, UniformThicknessDistribution
using NumericalEarth.SeaIces: sea_ice_dynamics, default_snow_thermodynamics
using NumericalEarth.EarthSystemModels: components
using Adapt
using NumericalEarth.EarthSystemModels.InterfaceComputations: LargeYeagerTransferCoefficients, ThreeEquationHeatFlux,
                                                              MomentumBasedFrictionVelocity, ZeroHeatContentMeltwater
using OceanBioME: DiscreteBiogeochemistry, NutrientsPlanktonDetritus

import Oceananigans.Biogeochemistry: include_biogeochemistry_transitions

# NumericalOcean computes every transition of this biogeochemistry in its own kernel, so none is included in the
# tracer tendency kernel (the fallback fails to compile for the GPU on Oceananigans 0.114: scripts/bgc_spinup.jl)
@inline include_biogeochemistry_transitions(::DiscreteBiogeochemistry{<:NutrientsPlanktonDetritus}, ::Val) = false

#####
##### The run
#####

haskey(ENV, "PHASE") || error("give PHASE: tuned or fixed")
phase = ENV["PHASE"]
phase in ("tuned", "fixed") || error("PHASE must be tuned or fixed, got $phase")

output_root = joinpath(NumericalOcean.output_dir[], "pi_spinup")
output_dir  = joinpath(output_root, phase)
tuned_dir   = joinpath(output_root, "tuned")

cycles = phase == "tuned" ? 10 : 3 # 4018-day cycles
wall_time_limit_hours = 70         # below the job file's 72 hours

# The neritic CaCO₃ sink (src/neritic_sink.jl): its rate until the tuning's first adjustment, mmol s⁻¹
neritic_sink_rate = 6.5 * 1e15 / (365 * 86400) # 6.5 Tmol CaCO₃ yr⁻¹

# The organic burial fraction is min(0.8, a + b F² / (h + F)²): the tuned phase solves for its half saturation h,
# from this value, mmol C m⁻² d⁻¹, with b as Dunne et al. (2007) have it (0.53)
burial_tuning = "half_saturation"
burial_half_saturation = 1.13

filename_prefix = "bgc_spinup" # as every BGC run, so that the plotting scripts read it unchanged

mkpath(output_dir)

start_date = DateTime(1958, 1, 1)
end_date   = DateTime(1969, 1, 1)

# 4018 days; the climatologies cycle every forcing_cycle / 11 = 365.27 days, in phase with the JRA55 calendar
forcing_cycle     = NumericalOcean.forcing_period(MultiYearJRA55(), start_date, end_date)
climatology_cycle = NumericalOcean.climatology_period(forcing_cycle)

# the reset state: the physics loop's checkpoint at 12240 days, 186 days into its fourth cycle (6 July 1958)
reset_dir   = NumericalOcean.OMIP_RESTART_DIR[] # the 1958--1968 physics loop
reset_time  = 12240days
reset_phase = reset_time - 3forcing_cycle

reset_paths, reset_times = NumericalOcean.checkpoint_times(reset_dir, "orca_checkpoint")
reset_index = findfirst(time -> abs(time - reset_time) < 1, reset_times)
isnothing(reset_index) && error("no checkpoint with its clock at $(reset_time / days) days in $reset_dir (found $(reset_times ./ days) days)")
reset_checkpoint = reset_paths[reset_index]

stop_time = reset_phase + cycles * forcing_cycle

@info "Preindustrial BGC spin-up, $phase phase: JRA55-do 1958--1968 looped every $(prettytime(forcing_cycle)), from " *
      "$(start_date + Second(reset_phase)) to model day $(stop_time / days), into $output_dir; " *
      "the physics is reset every cycle from $reset_checkpoint"

#####
##### The grid: eORCA1 with NumericalOcean's retuned straits and 100 levels
#####

grid = ORCA1(GPU())

# What is not said below is `forced_ocean_simulation`'s and `oaemip_biogeochemistry`'s default, which are this run's:
# the physics, the sea ice, the surface fluxes, the biogeochemistry's parameters, CESM2's aerosol deposition of 1849
# and the sedimentary iron source.

land = default_land(grid; start_date, end_date)

sediment = BurialSediment(grid; calcite_saturation_threshold = 0.8, particulate_burial_half_saturation = burial_half_saturation / 86400)

biogeochemistry = oaemip_biogeochemistry(grid; sediment)

# the mean loads of 1901--1910 in the corrected river files (scripts/rivers): PO₄ from DIP (IMAGE-GNM's total P), no
# river DOP or POP, the POC into DIC with the DIC and DOC, and the alkalinity from `Alk`. The period is mapped and
# cached on its first use
river_fluxes = default_river_fluxes(grid, biogeochemistry; land)

# the constant river fluxes, mmol m⁻² s⁻¹ (negative into the ocean), for plotting/co2_flux_pattern.jl
jldsave(joinpath(output_dir, filename_prefix * "_river_fluxes.jld2");
        (name => Array(interior(river_fluxes[name].condition)) for name in (:DIC, :Alk, :DOP, :PO₄, :POP) if haskey(river_fluxes, name))...)

# The neritic sink: the CaCO₃ the sediment cannot bury leaves the DIC and the alkalinity at the surface, where the rivers'
# alkalinity enters (the rivers' own fluxes, and the river file saved above, stay what the rivers bring)
neritic_sink = NeriticCalciteSink(grid, river_fluxes.Alk.condition; rate = neritic_sink_rate)

# its pattern (m⁻²): × the rate is the CaCO₃ leaving each column, for the budgets
jldsave(joinpath(output_dir, filename_prefix * "_neritic_sink_pattern.jld2"); pattern = Array(interior(neritic_sink.pattern)))

# the atmosphere has the CMIP6 preindustrial CO₂ of 1 January 1850 (Orr et al. 2017, §2.3); the tracers start from the
# BGCInit climatology (the ligand from 3 × Fe); T and S come from the reset state
simulation = forced_ocean_simulation(grid;
                                     biogeochemistry,
                                     age_tracer = true,
                                     atmosphere_tracers = (; pCO₂ = ConstantField(284.32)), # ppm
                                     start_date,
                                     end_date,
                                     land,
                                     river_fluxes,
                                     neritic_sink,
                                     T_and_S_initialisation_dataset = nothing,
                                     stop_time)

simulation.wall_time_limit = wall_time_limit_hours * 3600

ocean = simulation.model.ocean.model

#####
##### The physics reset
#####

component_clock(::Nothing) = nothing
component_clock(component::Simulation) = component_clock(component.model)
component_clock(component) = hasproperty(component, :clock) ? component.clock : nothing

"the coupled model's clock and those of its components"
model_clocks(model) = Clock[model.clock, filter(!isnothing, map(component_clock, collect(components(model))))...]

global_integral(integral) = (compute!(integral); Float64(only(Array(interior(integral)))))

"""
    restore_physics!(model, checkpoint)

Set the physics of `model` (temperature, salinity, velocities, free surface, sea ice, turbulent kinetic energy) to
the physics-only `checkpoint`'s, leaving the tracers the checkpoint does not hold and every clock as they are.
"""
function restore_physics!(model, checkpoint)
    clocks = model_clocks(model)
    saved  = deepcopy.(clocks)

    restore_prognostic_state!(model, load_checkpoint_state(checkpoint).model)

    for (clock, saved_clock) in zip(clocks, saved), name in fieldnames(Clock)
        setfield!(clock, name, getfield(saved_clock, name))
    end

    # the restore left the prescribed forcing's in-memory windows and the interface fluxes at the checkpoint's clock
    update_state!(model.atmosphere)
    update_state!(model.land)
    update_state!(model.radiation)
    update_state!(model)

    GC.gc()

    return nothing
end

"""
A callback which restores the physics from `checkpoint` (`restore_physics!`) at `phase + n period` for n = 1, 2, ...
Call it every iteration. The number of resets made is saved in the run's checkpoints, so a picked-up run
makes each reset once whether its checkpoint was written before or after the reset at that time.

At each reset it logs the inventories either side of it and the drift over the cycle that has just ended: the
change of each inventory, and of the two burial parameters, since just after the previous reset (or the start of
the run), which are saved in the checkpoints too.
"""
mutable struct PhysicsReset{I}
              checkpoint :: String
                   phase :: Float64 # s
                  period :: Float64 # s
                  resets :: Int
             inventories :: I       # global integrals to log either side of a reset
           previous_time :: Float64 # s; NaN until there is a previous state to compare with
    previous_inventories :: Vector{Float64} # mmol, just after the previous reset
         previous_burial :: Vector{Float64} # the particulate burial coefficient and the saturated calcite burial fraction then
end

PhysicsReset(checkpoint, phase, period, inventories) =
    PhysicsReset(checkpoint, Float64(phase), Float64(period), 0, inventories, NaN, fill(NaN, length(inventories)), fill(NaN, 2))

function burial_parameters(model)
    sediment = model.ocean.model.biogeochemistry.sediment
    return Float64[sediment.particulate_burial_coefficient[], sediment.saturated_calcite_burial_fraction[]]
end

"keep the state of `model` at `time` (now, or as just computed) for the next reset's drift"
function remember!(reset::PhysicsReset, model, time, inventories = map(global_integral, reset.inventories))
    reset.previous_time = time
    reset.previous_inventories .= values(inventories)
    reset.previous_burial .= burial_parameters(model)
    return nothing
end

function (reset::PhysicsReset)(simulation)
    model = simulation.model
    time  = model.clock.time

    # the checkpointer, on the same schedule, aligns a time step with every reset; 1 s for the rounding of the clock
    time ≥ reset.phase + (reset.resets + 1) * reset.period - 1 || return nothing

    before = map(global_integral, reset.inventories)
    restore_physics!(model, reset.checkpoint)
    after  = map(global_integral, reset.inventories)
    reset.resets += 1

    changes = join(("$name $(before[name]) → $(after[name]) ($(100 * (after[name] - before[name]) / before[name]) %)" for name in keys(before)), ", ")
    @info "Physics reset $(reset.resets) at model day $(time / days) from $(reset.checkpoint); inventories (mmol): $changes"

    if isfinite(reset.previous_time)
        years = (time - reset.previous_time) / 365.25days
        drifts = String[]

        for (n, name) in enumerate(keys(before))
            change = before[name] - reset.previous_inventories[n]
            # 12.011 g C mol⁻¹: mmol → Pg C
            name == :DIC && push!(drifts, "ocean carbon $(round(change * 12.011e-18 / years, sigdigits = 3)) Pg C yr⁻¹ (OMIP criterion: 0.01 in the air–sea flux)")
            push!(drifts, "$name $(round(100 * change / reset.previous_inventories[n] / years * 100, sigdigits = 3)) % per century")
        end

        burial = burial_parameters(model)
        @info "Drift over the $(round(years, digits = 2)) years to reset $(reset.resets): " * join(drifts, ", ") *
              "; particulate burial coefficient $(burial[1]) ($(round(burial[1] - reset.previous_burial[1], sigdigits = 3)) over the cycle), " *
              "saturated calcite burial fraction $(burial[2]) ($(round(burial[2] - reset.previous_burial[2], sigdigits = 3)))" *
              "; burial half saturation $(model.ocean.model.biogeochemistry.sediment.particulate_burial_half_saturation[] * 86400) mmol C m⁻² d⁻¹" *
              "; neritic CaCO₃ sink $(neritic_sink.rate[] * 365 * 86400 / 1e15) Tmol yr⁻¹"
    end

    remember!(reset, model, time, after)

    return nothing
end

Oceananigans.prognostic_state(reset::PhysicsReset) = (; resets = reset.resets,
                                                        previous_time = reset.previous_time,
                                                        previous_inventories = reset.previous_inventories,
                                                        previous_burial = reset.previous_burial)

function Oceananigans.restore_prognostic_state!(reset::PhysicsReset, from)
    reset.resets = from.resets

    # checkpoints written before the drift was logged hold only the count: the first drift is then a cycle later
    if hasproperty(from, :previous_time)
        reset.previous_time = from.previous_time
        copyto!(reset.previous_inventories, from.previous_inventories)
        copyto!(reset.previous_burial, from.previous_burial)
    end

    return reset
end

Oceananigans.restore_prognostic_state!(::PhysicsReset, ::Nothing) = nothing

inventories = (; (name => Field(Integral(ocean.tracers[name])) for name in (:PO₄, :DIC, :Alk, :O₂) if name in keys(ocean.tracers))...)

physics_reset = PhysicsReset(reset_checkpoint, reset_phase, forcing_cycle, inventories)

# added, as the burial tuning, before the pickup, which restores its state
add_callback!(simulation, physics_reset, IterationInterval(1), name = :physics_reset)

#####
##### The sediment burial: tuned to the rivers, or fixed
#####

# mmol s⁻¹ into the ocean (the fluxes are negative into the ocean); there is no river organic phosphorus
river_total(name) = haskey(river_fluxes, name) ? -global_integral(Field(Integral(river_fluxes[name].condition))) : 0.0
river_input = (PO₄ = river_total(:PO₄), DOP = river_total(:DOP) + river_total(:POP), Alk = river_total(:Alk))

@info "River PO₄ $(river_input.PO₄ * 365days / 1e15), organic P $(river_input.DOP * 365days / 1e15), " *
      "alkalinity $(river_input.Alk * 365days / 1e15) Tmol yr⁻¹"

burial_parameters_file = joinpath(output_dir, "burial_parameters.jld2")

if phase == "tuned"
    # the floor fluxes of the last forcing cycle (of what there is until then), the parameters adjusted once a year
    add_callback!(simulation, SedimentBurialTuning(simulation; river_input, averaging_window = forcing_cycle, adjustment_interval = climatology_cycle,
                                                     tuned_parameter = Symbol(burial_tuning), neritic_sink),
                  IterationInterval(1), name = :sediment_burial_tuning) # every iteration: see the docstring
end

add_callback!(simulation, NaNChecker(fields = ocean.tracers[(:PO₄, :DIC, :Fe, :Lig)], erroring = true), IterationInterval(100),
              name = :bgc_nan_checker)

#####
##### Output: annual 3-D means and monthly surface means and integrals, a file per cycle
#####

omip_diagnostics!(simulation; async = true, output_dir, filename_prefix,
                  field_mean_interval = 30days,
                  surface_averaging_interval = 30days,
                  field_averaging_interval = 365days,
                  file_splitting_interval = forcing_cycle)

oaemip_diagnostics!(simulation; async = true, output_dir, filename_prefix,
                    surface_averaging_interval = 30days,
                    field_averaging_interval = 365days,
                    file_splitting_interval = forcing_cycle)

sediment_diagnostics!(simulation; async = true, output_dir, filename_prefix, neritic_sink,
                      averaging_interval = 30days,
                      file_splitting_interval = forcing_cycle)

# NumericalOcean's biogeochemistry output has neither the age nor the ligand
for (name, tracer) in pairs((age = ocean.tracers.age, ligand = ocean.tracers.Lig))
    writer = JLD2Writer(ocean, NamedTuple{(name == :age ? :age : :Lig,)}((tracer,));
                        including = Symbol[],
                        schedule = AveragedTimeInterval(365days),
                        dir = output_dir,
                        filename = filename_prefix * "_" * string(name),
                        file_splitting = TimeInterval(forcing_cycle),
                        overwrite_files = true,
                        jld2_kw = Dict(:compress => ZstdFilter()))

    NumericalOcean.add_output_writer!(simulation, name, writer; async = true)
end

# The calcium carbonate above the sea floor, which NumericalOcean's output has none of (mmol CaCO₃ m⁻² s⁻¹): what forms
# in each column (rain ratio × primary production, of which the particulate fraction sinks), as the annual vertical
# integrals, and what sinks through the face the POP export is saved at, as the monthly exports. In a run picked up
# from a checkpoint written without them their averaging windows are counted from the pickup
let bgc = ocean.biogeochemistry.underlying_biogeochemistry,
    precipitation = OceanBioME.Models.NutrientsPlanktonDetritusModels.InorganicCarbonModels.biological_calcium_carbonate_precipitation,
    auxiliary_fields = Oceananigans.Biogeochemistry.biogeochemical_auxiliary_fields(ocean.biogeochemistry),
    sinking_flux = bgc.inorganic_carbon.sinking.flux,
    z_export = Oceananigans.Architectures.on_architecture(CPU(), znodes(bgc.detritus.sinking.flux.POP)),
    k_export = findmin(abs, z_export .+ 100)[2] # as NumericalOcean's `oaemip_diagnostics!` finds the POP export's

    CaCO₃_formation = Field(Integral(KernelFunctionOperation{Center, Center, Center}(precipitation, ocean.grid, bgc.plankton, bgc,
                                                                                     Oceananigans.fields(ocean), auxiliary_fields),
                                     dims = 3))

    CaCO₃_export = sinking_flux.soft_CaCO₃ + sinking_flux.hard_CaCO₃

    writer = JLD2Writer(ocean, (; CaCO₃_formation);
                        indices = (:, :, 1),
                        including = Symbol[],
                        schedule = AveragedTimeInterval(365days),
                        dir = output_dir,
                        filename = filename_prefix * "_bgc_calcium_carbonate_formation",
                        file_splitting = TimeInterval(forcing_cycle),
                        overwrite_files = true,
                        jld2_kw = Dict(:compress => ZstdFilter()))

    NumericalOcean.add_output_writer!(simulation, :bgc_calcium_carbonate_formation, writer; async = true)

    writer = JLD2Writer(ocean, (; CaCO₃_export);
                        indices = (:, :, k_export),
                        including = Symbol[],
                        schedule = AveragedTimeInterval(30days),
                        dir = output_dir,
                        filename = filename_prefix * "_bgc_calcium_carbonate_export",
                        file_splitting = TimeInterval(forcing_cycle),
                        overwrite_files = true,
                        jld2_kw = Dict(:compress => ZstdFilter()))

    NumericalOcean.add_output_writer!(simulation, :bgc_calcium_carbonate_export, writer; async = true)
end

# every cycle from the start of the run, so at every reset; they are not cleaned up (~8.5 GB each)
checkpointer!(simulation; output_dir, filename_prefix, checkpoint_interval = forcing_cycle)

#####
##### The initial state, or the pickup
#####

"`collection[name]`, whether the checkpoint's reader keyed it by `Symbol` or `String`"
entry(collection, name) = haskey(collection, name) ? collection[name] : collection[string(name)]

"the latest checkpoint of the tuned run written at a reset: its path and model time"
function tuned_checkpoint()
    paths, times = NumericalOcean.checkpoint_times(tuned_dir, filename_prefix * "_checkpoint")
    since_reset(time) = abs(mod(time - reset_phase + forcing_cycle / 2, forcing_cycle) - forcing_cycle / 2)
    n = findlast(time -> since_reset(time) < 1, times)
    isnothing(n) && error("no checkpoint of $tuned_dir was written at a reset (model day 186 + 4018 n): $(times ./ days) days")
    return paths[n], times[n]
end

pickup = any(file -> startswith(file, filename_prefix * "_checkpoint_iteration"), readdir(output_dir))

if pickup
    # the whole simulation (model, clock, output writers, callbacks), with the writers set to append
    set!(simulation; checkpoint = :latest)
    prepare_output_for_pickup!(simulation)

    # a reset due at the checkpoint's time and not yet made (the checkpoint was written before it)
    physics_reset(simulation)
else
    if phase == "fixed"
        path, time = tuned_checkpoint()
        @info "Fixed phase: the biogeochemical state and burial parameters of $path (model day $(time / days) of the tuned run)"

        state = load_checkpoint_state(path)
        tuning = entry(entry(state.callbacks, :sediment_burial_tuning), :func)

        jldsave(burial_parameters_file;
                particulate_burial_coefficient = Float64(entry(tuning, :particulate_burial_coefficient)),
                saturated_calcite_burial_fraction = Float64(entry(tuning, :saturated_calcite_burial_fraction)),
                # mmol C m⁻² s⁻¹; a checkpoint from before it could be tuned has none, and the run had this setting
                particulate_burial_half_saturation = haskey(tuning, :particulate_burial_half_saturation) || (applicable(haskey, tuning, "particulate_burial_half_saturation") && haskey(tuning, "particulate_burial_half_saturation")) ?
                    Float64(entry(tuning, :particulate_burial_half_saturation)) : burial_half_saturation / 86400,
                # mmol CaCO₃ s⁻¹; none in a checkpoint of a run without the sink
                neritic_calcite_sink = haskey(tuning, :neritic_calcite_sink) || (applicable(haskey, tuning, "neritic_calcite_sink") && haskey(tuning, "neritic_calcite_sink")) ?
                    Float64(entry(tuning, :neritic_calcite_sink)) : 0.0,
                tuned_checkpoint = path, tuned_time = time)

        restore_prognostic_state!(simulation.model, state.model)
        state = nothing
    end

    # the reset physics under whatever tracers the model has (BGCInit's, or the tuned run's), then the clock to 6 July 1958
    restore_physics!(simulation.model, reset_checkpoint)
    NumericalOcean.set_restart_clock!(simulation.model, reset_phase)
    simulation.initialized = false

end

# the fixed phase's burial parameters are in no checkpoint of its own, so every job sets them
if phase == "fixed"
    coefficient, fraction = jldopen(file -> (file["particulate_burial_coefficient"], file["saturated_calcite_burial_fraction"]), burial_parameters_file)
    bgc_sediment = ocean.biogeochemistry.sediment
    bgc_sediment.particulate_burial_coefficient[]    = coefficient
    bgc_sediment.saturated_calcite_burial_fraction[] = fraction
    bgc_sediment.particulate_burial_half_saturation[] = jldopen(burial_parameters_file) do file
        haskey(file, "particulate_burial_half_saturation") ? file["particulate_burial_half_saturation"] : burial_half_saturation / 86400
    end

    # the neritic sink the tuned run ended with (the setting's rate where the file has none)
    fixed_sink = jldopen(file -> haskey(file, "neritic_calcite_sink") ? file["neritic_calcite_sink"] : nothing, burial_parameters_file)

    isnothing(fixed_sink) || set_neritic_sink!(neritic_sink, fixed_sink)
    @info "Neritic CaCO₃ sink fixed at $(neritic_sink.rate[] * 365 * 86400 / 1e15) Tmol yr⁻¹"
    @info "Sediment burial fixed: particulate burial coefficient $coefficient, half saturation $(bgc_sediment.particulate_burial_half_saturation[] * 86400) mmol C m⁻² d⁻¹, " *
          "saturated calcite burial fraction $fraction (from $burial_parameters_file)"
end

# a new run's first cycle drifts from this state
pickup || remember!(physics_reset, simulation.model, Float64(reset_phase))

try
    run!(simulation; checkpoint_at_end = true)
finally
    flush_output!(simulation) # write anything still queued
end
