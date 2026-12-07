# The script of the OAEMIP historical runs, as it was run from the OAEMIP repository (scripts/historical.jl there),
# with this changed: what it took from OAEMIP's package and included from OAEMIP's scripts (the pickup of the output,
# `transient_river_fluxes`, the ERA5 correction and its looped record time) it now takes from NumericalOcean; its
# options are fixed at what the runs had; and its directories are NumericalOcean's. The paths it names as
# scripts/..., notes/... and src/... are OAEMIP's; of those scripts only historical_era5.jl and
# historical_outputs.jl are here, beside it. See the README beside this file for what the directories have to hold.
# In this form the script has been parsed, not run.
#
# The historical run of the OAEMIP biogeochemistry, from the preindustrial spin-up (scripts/pi_spinup.jl, its fixed
# phase) to the end of 2025, with the alkalinity releases of the OAEMIP protocol in carbonate system replicates.
# The physics and the biogeochemistry are the spin-up's; what changes with time is the atmospheric CO₂ (the Global
# Carbon Budget's record), the aerosol deposition (CESM2's, 1849--2015) and the rivers (RivR2O, 1901--2024).
#
# One main run and three branches (Jago, 29 November: one main run and a branch for each release year, six replicates
# in each, for the time to solution: 17 replicates in one run step at about 0.6 s, six at about 0.33). Stages, chosen
# with STAGE, each in its own directory <output_dir>/historical/<STAGE> and each started from a checkpoint of the stage before
# it (the one written at its end, or for a branch the one the jra stage writes where the branch leaves it):
#
#   The main run: 2 replicates, the historical CO₂ (1) and the spin-up's 284.32 ppm (2), which are the Global Carbon
#   Budget's simulations A and D
#
#   STAGE       model dates                     forcing
#   industrial  1 July 1804 -- 6 July 1958      JRA55-do 1958--1968 looped every 4018 days, the physics put back to
#               (14 loops; the dates are        the reset state at the end of every loop, as scripts/pi_spinup.jl
#               nominal, see "clocks")
#   jra         6 July 1958 -- 1 January 2020   JRA55-do 1958--2019 at its dates, once, with a checkpoint on each of
#               (day 186 -- 22645)              days 14244.25, 14974.75 and 16435.75 for the branches
#   era5        1 January 2020 -- 2026          ERA5 corrected onto JRA55-do (scripts/historical_era5.jl)
#
#   The branches: 6 replicates, a control of the branch's own with the historical CO₂ (1) and the year's five releases
#   (2--6: oman, kuroshio, tasmania, california, labrador, the protocol's order), every one a copy of the main run's
#   replicate 1 where the branch leaves it
#
#   oae97       day 14244.25 -- 22645           from jra's checkpoint of that day; JRA55-do at its dates
#   oae99       day 14974.75 -- 22645           the same
#   oae03       day 16435.75 -- 22645           the same
#   oae97_era5, oae99_era5, oae03_era5          each from the end of its branch, 1 January 2020 -- 2026, ERA5
#
# (days of a clock whose zero is 1 January 1958: 06:00 on 31 December 1996, 18:00 on 31 December 1998 and 2002, and
# 00:00 on 1 January 2020. The boundaries are n × 365.25 − 0.5 days, where the output's averaging windows of
# 365.25 / 12 days end, scripts/historical_outputs.jl; they are the constants of the table below and nowhere else.
# The main run is not cut at them (Jago, 30 November: why four jobs): it has two replicates throughout and only
# leaves a checkpoint for each branch, which can start as soon as its checkpoint is there.)
#
# The replicates (`oaemip_biogeochemistry(grid; carbonate_replicates)`, tracers DIC1, Alk1, DIC2, ...) share the
# physics and the biology and differ in their atmosphere or their alkalinity. A release is 1 Tmol of alkalinity over
# the 365 days from 00:00 on 1 January of its year (1997, 1999, 2003) at oman (the Western Arabian Sea, 59.5° E
# 13.5° N), kuroshio (134.5° E 26.5° N), tasmania (141.5° E 44.5° S), california (127.5° W 40.5° N) or labrador
# (49.5° W 55.5° N), and is differenced against replicate 1 of its own branch: the same physics to the bit, whatever
# another run's is. A branch's replicate 1 and the main run's are the same experiment, and are the same numbers only
# if two runs from one checkpoint reproduce each other.
#
# Each release is NumericalOcean's `GaussianInjection` (σ = 250 km, cut off at 3σ) as a forcing of its replicate's
# alkalinity. A release starts 0.25 to 0.75 days after its branch does: nothing here takes the two to be the same
# time, only that the branch starts first (checked below).
#
# How a stage starts (a job which finds a checkpoint of its own in its directory picks that up instead, with its
# output writers and callbacks, and appends to the output, scripts/pickup_output.jl):
#
#   industrial  from the latest checkpoint the spin-up's fixed phase wrote at a reset: its ocean and sea
#               ice, with its one carbonate system given to both replicates (DIC1 = DIC2 = DIC, Alk1 = Alk2 = Alk),
#               then the reset physics and the clock at 186 days, as the fixed phase itself starts.
#   the others  the whole prognostic state of the ocean and the sea ice (velocities, free surface, vertical
#               coordinate, temperature, salinity, TKE, age, every biogeochemical tracer, the sea ice) from the
#               stage before's checkpoint at the time this one starts: its end, or for a branch the year boundary
#               it leaves the jra stage on (the start is refused if there is none at that time). Every replicate that checkpoint does not have is a copy of its replicate 1, and where
#               a branch leaves the main run every one of its replicates is (the main run's replicate 2, the
#               preindustrial one, is not carried). The output
#               writers and callbacks of the stage before are not restored: the stage starts at iteration 0 with its
#               clock at its start time, so every schedule starts there. STAGE=jra then has the reset physics
#               restored over it once more (the industrial stage's last step made the same reset, so its physics is
#               the reset state on 6 July 1958) and is never reset again.
#
#   What a checkpoint holds and what it does not (read in Oceananigans 0.114.1 and NumericalEarth jsw/for-oaemip):
#   the model's state is the tracers, velocities, free surface, vertical coordinate, closure fields and the sea ice;
#   the time stepper (split Runge--Kutta) and the boundary conditions hold nothing. The sediment has no state (its
#   parameters are set by every job, below). The surface pH each replicate's gas exchange starts its carbonate solve
#   from (`model.interfaces.properties.DIC<n>.water_concentration.pH`) is NOT in a checkpoint (the interfaces save
#   nothing): it starts at zero in every job, pickups included, where the solver falls back to a first guess of 8,
#   so there is nothing to copy to a new replicate. The one state outside the model which is carried across is the
#   total water `NormalizeTotalWater` holds the ocean, sea ice and snow to: it is a callback's, measured when the
#   simulation is built (before any restore), and is set here to the stage before's so the sea level's reference is
#   one number through the run.
#
# Clocks. For jra and the oae stages time zero is 1 January 1958, where the JRA55-do record starts. For era5 it is
# 1 January 2020 (the ERA5 series start there; notes/era5_switch_handoff.md, section 3). For industrial it is
# 1 January 1958 less 14 × 4018 days, 28 December 1803, and the stage runs from 186 days for 14 loops, so that it
# ends on 6 July 1958 by the calendar; its JRA55-do forcing and climatologies cycle as in the spin-up, so within it
# the season is the loop's (3 leap days every 11 years) and the calendar date is nominal, 4 days out at most.
#
# What is dated, and how it is kept from wrapping (Oceananigans' `Clamp()`: linear interpolation between a series'
# nodes, its end values held outside them):
#
#   atmospheric CO₂   NumericalOcean's `GCBCO₂` (the record in this repository), deseasonalised, dated from the clock's zero, to a
#                     month past the stage's end; replicate 2's is a constant (`pCO₂2`, which the gas exchange gives
#                     replicate 2 in the place of `pCO₂`)
#   deposition        `CESMDeposition` (src/cesm_aerosol_deposition.jl) over the stage's months, the years before
#                     1849 and after 2015 as those. Its time zero is its first month, which must be the clock's
#                     zero: 1 January 1958 and 2020, and 1 January 1804 for industrial, 4 days after that clock's
#                     zero, so its months lead the nominal date by 4 days there (they are in phase with the loop's
#                     season at the stage's start and with the calendar at its end to the same 4 days).
#   rivers            the corrected RivR2O loads of 1901--2024 (the spin-up's files) as annual values at the middle
#                     of each year, interpolated between; before the middle of 1900 the mean of 1901--1910 which the
#                     spin-up had, from there to the middle of 1901 moving to 1901's; after the middle of 2024,
#                     2024's. NumericalOcean's `RivR2OSurfaceFlux` cannot do this (its series always wraps and is
#                     dated in 365-day years from 1 January of its first year), so the loads are read with its
#                     `river_load_data` and given to its `RiverLoad` with these times (`transient_river_fluxes`).
#                     The neritic CaCO₃ sink keeps the pattern of the spin-up's constant mean
#   JRA55-do          in jra and the oae stages the atmosphere, radiation and runoff are read at the clock's date and
#                     the stage ends where the record does (in era5 the runoff is the looped end of the record, and
#                     ERA5 is `Clamp`ed too: scripts/historical_era5.jl). In industrial it cycles, as in the spin-up
#
#   The salinity restoring's and the chlorophyll's monthly climatologies cycle every mean year of the stage's forcing
#   span in every stage: they are not dated.
#
# The biogeochemistry is the spin-up's best setup (notes/pi_spinup_state_2026-11-29.md), hard-wired below, with no
# burial tuning and no Anderson acceleration: the organic burial's coefficient and half
# saturation, the saturated calcite burial fraction and the neritic sink's rate are those the fixed phase had, in
# the fixed phase's burial_parameters.jld2. They are in no checkpoint, so every job sets them: the file is copied into the
# industrial stage's directory when that stage starts and from each stage's directory into the next one's.
#
# Each job stops itself on a checkpoint 70 hours into its run and the next carries on from the latest
# checkpoint in the stage's directory, so submit the same line again until the log says the stage is complete; the
# checkpoint written when the run reaches the stage's stop time is the one the next stage starts from. A job
# submitted for a complete stage does nothing.
#
# The checkpoints of every stage but industrial are on the year boundaries of the output's windows (n × 365.25 − 0.5
# days of the 1958 clock, n × 365.25 of the ERA5 one), every year in the main run, so a run can be started from the
# end of any year (Jago, 30 November), as the branches are from the ends of 1996, 1998 and 2002.
#
# The ERA5 stages need more than the others: historical_era5.jl loads CDSAPI.
#
# The only setting is STAGE (required): one of the names above. Everything else is what the runs had. The
# directories are NumericalOcean's (`output_dir[]`, `bgc_dir[]`, `OMIP_RESTART_DIR[]`, which `auto_config_directories!`
# sets): the stages are in <output_dir>/historical/<STAGE> and the spin-up's fixed phase, which STAGE=industrial
# starts from, is <output_dir>/pi_spinup/fixed (examples/preindustrial_spinup).
#
#   julia --project --threads=4 --gcthreads=4,1 examples/historical/historical.jl   (async output and the prefetch need ≥ 2 threads)

using NumericalOcean
using NumericalEarth, Oceananigans, OceanBioME, Dates, CUDA
using Oceananigans.Units
using Oceananigans: prognostic_state, restore_prognostic_state!
using Oceananigans.Fields: ConstantField
using Oceananigans.Diagnostics: NaNChecker
using Oceananigans.OutputReaders: Cyclical, Clamp
using Oceananigans.OutputWriters: load_checkpoint_state
using Oceananigans.TimeSteppers: Clock, update_state!
using Oceananigans.TurbulenceClosures: TriadIsopycnalSkewSymmetricDiffusivity
using Oceananigans.TurbulenceClosures.TKEBasedVerticalDiffusivities: CATKEMixingLength
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using Oceananigans.Architectures: architecture
using Statistics: mean
using JLD2: jldopen
using OMIPSimulations: νhb, salinity_surface_restoring, NormalizeTotalWater
using ClimaSeaIce: IncrementalRemapping, ConductiveFlux, UniformThicknessDistribution
using NumericalEarth.SeaIces: sea_ice_dynamics, default_snow_thermodynamics
using NumericalEarth.EarthSystemModels: components
using Adapt
using NumericalEarth.EarthSystemModels.InterfaceComputations: LargeYeagerTransferCoefficients, ThreeEquationHeatFlux,
                                                              MomentumBasedFrictionVelocity, ZeroHeatContentMeltwater
using OceanBioME: DiscreteBiogeochemistry, NutrientsPlanktonDetritus
using OceanBioME.Models.GasExchangeModel.ScaledGasTransferVelocity: JRA55, ERA5

import Oceananigans.Biogeochemistry: include_biogeochemistry_transitions

include("historical_outputs.jl")

# NumericalOcean computes every transition of this biogeochemistry in its own kernel, so none is included in the
# tracer tendency kernel (the fallback fails to compile for the GPU on Oceananigans 0.114: scripts/bgc_spinup.jl)
@inline include_biogeochemistry_transitions(::DiscreteBiogeochemistry{<:NutrientsPlanktonDetritus}, ::Val) = false

#####
##### The stages: the one place their times are written
#####

jra_clock_start = DateTime(1958, 1, 1) # time zero of jra and the oae stages: the start of the JRA55-do record

loop_days        = 4018     # the JRA55-do 1958--1968 loop, checked against the forcing's own period below
industrial_loops = 14
reset_day        = 186.0    # 6 July 1958: where in the loop the reset state is, and where the record is joined

# days of the 1958 clock, each a whole number of 5400 s steps from the one before it. The output's averaging windows
# end on the first three (n × 365.25 − 0.5 days for the 39th, 41st and 45th year; scripts/historical_outputs.jl)
oae97_start_day = 14244.25  # 06:00 on 31 December 1996
oae99_start_day = 14974.75  # 18:00 on 31 December 1998
oae03_start_day = 16435.75  # 18:00 on 31 December 2002
era5_start_day  = 22645.0   # 00:00 on 1 January 2020, where our JRA55-do files end: not to be moved

# days of the ERA5 clock (zero on 1 January 2020). 2192 is 1 January 2026; NumericalEarth's ERA5 dates stop at 00 UTC
# on 31 December 2025, so the last day is forced with that hour held: 2191 stops there instead
era5_stop_day = 2192.0

era5_clock_start = jra_clock_start + Day(22645)
era5_clock_start == DateTime(2020, 1, 1) && era5_start_day == 22645 ||
    error("the ERA5 stage's clock is zeroed on 1 January 2020, day 22645 of the 1958 clock, where the stage before must end")

# the release sites, (λ, φ) in degrees east and north: site n of a branch's year into its replicate 1 + n
release_sites = [(name = "oman",       center = (  59.5,  13.5)),
                 (name = "kuroshio",   center = ( 134.5,  26.5)),
                 (name = "tasmania",   center = ( 141.5, -44.5)),
                 (name = "california", center = (-127.5,  40.5)),
                 (name = "labrador",   center = (- 49.5,  55.5))]

release_years    = (1997, 1999, 2003) # none a leap year: 365 days is the whole of each
total_injection  = 1e15               # mmol: 1 Tmol
release_duration = 365days

# `forcing`: loop (the spin-up's cycled JRA55-do), jra (the record at its dates) or era5. `release_year`: nothing for
# the main run (replicate 1 the historical CO₂, 2 the preindustrial), a branch's year (1 its control, 2--6 its releases)
main_stage(previous, start_day, stop_day) =
    (; previous, clock_start = jra_clock_start, start_day, stop_day, replicates = 2, forcing = :jra, release_year = nothing)

branch_stage(previous, release_year, start_day) =
    (; previous, clock_start = jra_clock_start, start_day, stop_day = era5_start_day,
       replicates = 1 + length(release_sites), forcing = :jra, release_year)

era5_stage(previous, replicates, release_year) =
    (; previous, clock_start = era5_clock_start, start_day = 0.0, stop_day = era5_stop_day, replicates, forcing = :era5, release_year)

stages = (industrial = (previous = nothing, clock_start = jra_clock_start - Day(industrial_loops * loop_days),
                        start_day = reset_day, stop_day = reset_day + industrial_loops * loop_days, replicates = 2, forcing = :loop,
                        release_year = nothing),
          jra        = main_stage(:industrial, reset_day, era5_start_day),
          era5       = era5_stage(:jra, 2, nothing),
          oae97      = branch_stage(:jra, 1997, oae97_start_day),
          oae99      = branch_stage(:jra, 1999, oae99_start_day),
          oae03      = branch_stage(:jra, 2003, oae03_start_day),
          oae97_era5 = era5_stage(:oae97, 1 + length(release_sites), 1997),
          oae99_era5 = era5_stage(:oae99, 1 + length(release_sites), 1999),
          oae03_era5 = era5_stage(:oae03, 1 + length(release_sites), 2003))

"the date of `time` (s) on the clock of the stage `s`"
stage_date(s, time) = s.clock_start + NumericalOcean.seconds_to_period(time)

releases = [(name = site.name, center = site.center, year = year, start_date = DateTime(year, 1, 1), replicate = 1 + n)
            for year in release_years for (n, site) in enumerate(release_sites)]

# where the jra stage leaves a checkpoint for a branch, days of its clock
branch_days = (oae97_start_day, oae99_start_day, oae03_start_day)

# a branch must start before its releases do, and where the main run leaves a checkpoint for it
for (name, s) in pairs(stages)
    (isnothing(s.release_year) || s.forcing != :jra) && continue
    starts = stage_date(s, s.start_day * days)
    starts ≤ DateTime(s.release_year, 1, 1) || error("the releases of $(s.release_year) start before their branch $name does ($starts)")
    s.previous == :jra && s.start_day in branch_days && stages.jra.start_day < s.start_day < stages.jra.stop_day ||
        error("the branch $name does not start where the main run's jra stage leaves a checkpoint ($branch_days)")
end

#####
##### The run
#####

haskey(ENV, "STAGE") || error("give STAGE: one of $(join(keys(stages), ", "))")
stage = ENV["STAGE"]
Symbol(stage) in keys(stages) || error("STAGE must be one of $(join(keys(stages), ", ")), got $stage")

this_stage = stages[Symbol(stage)]

output_root  = joinpath(NumericalOcean.output_dir[], "historical")
output_dir   = joinpath(output_root, stage)
previous_dir = isnothing(this_stage.previous) ? nothing : joinpath(output_root, string(this_stage.previous))
fixed_dir    = joinpath(NumericalOcean.output_dir[], "pi_spinup", "fixed") # the spin-up's fixed phase

wall_time_limit_hours = 70 # below the job file's 72 hours

# whole years of 365.25 days between a stage's checkpoints, which are on the year boundaries: every year in the main
# run, every five in a branch (industrial writes one every 4018 days, at each reset)
checkpoint_interval = (isnothing(this_stage.release_year) ? 1 : 5) * 365.25days

filename_prefix = "historical"
fixed_prefix    = "bgc_spinup" # scripts/pi_spinup.jl's

mkpath(output_dir)

clock_start_date = this_stage.clock_start
start_time = this_stage.start_day * days
stop_time  = this_stage.stop_day * days
stop_date  = stage_date(this_stage, stop_time)

replicate_count = this_stage.replicates

# the main run's replicate 2 has the preindustrial CO₂; a branch has none, and starts every replicate from the main
# run's first where it leaves it (its later stage carries on from its own)
has_preindustrial = isnothing(this_stage.release_year)
leaving_main = !has_preindustrial && isnothing(stages[this_stage.previous].release_year)

# the releases the stage's replicates are for, for the output, and those which are under way at some time in it
stage_releases  = filter(release -> release.year == this_stage.release_year, releases)
release_time(release) = NumericalOcean.period_to_seconds(release.start_date - clock_start_date) # s on this stage's clock
active_releases = filter(release -> release_time(release) < stop_time && release_time(release) + release_duration > start_time, stage_releases)

# the forcing's span: the clock's zero is its start_date except in the industrial stage, which cycles the loop
start_date, end_date = this_stage.forcing == :loop ? (DateTime(1958, 1, 1), DateTime(1969, 1, 1)) :
                       this_stage.forcing == :jra  ? (DateTime(1958, 1, 1), DateTime(2020, 1, 1)) :
                                                     (DateTime(2020, 1, 1), DateTime(2026, 1, 1))

this_stage.forcing == :loop || start_date == clock_start_date || error("the forcing of $stage starts on $start_date and its clock on $clock_start_date")
stop_date ≤ end_date || error("$stage stops on $stop_date, after its forcing's end, $end_date")

# 4018 days for the loop; the climatologies cycle every mean year of the span (365.27 days for the loop, 365.24 for
# 1958--2019, 365.33 for 2020--2025), in phase with the calendar at its start and its end
forcing_cycle     = NumericalOcean.forcing_period(MultiYearJRA55(), start_date, end_date)
climatology_cycle = NumericalOcean.climatology_period(forcing_cycle)

this_stage.forcing == :loop && forcing_cycle != loop_days * days && error("the loop is $(forcing_cycle / days) days, not $loop_days")

@info "Historical run, stage $stage: $(stage_date(this_stage, start_time)) (model day $(start_time / days)) to $stop_date " *
      "(model day $(stop_time / days)) of a clock zeroed on $clock_start_date, into $output_dir; $replicate_count carbonate " *
      "systems; forcing: " * (this_stage.forcing == :loop ? "JRA55-do 1958--1968 looped every $(prettytime(forcing_cycle)), the physics reset every loop" :
                              this_stage.forcing == :jra  ? "JRA55-do at its dates, held (not wrapped) past its last record" :
                                                            "ERA5 corrected onto JRA55-do (historical_era5.jl)")

@info "Replicate 1: the historical CO₂" * (has_preindustrial ? "; 2: 284.32 ppm" : " (the branch's own control)") *
      (isempty(stage_releases) ? "" : "; " * join(("$(r.replicate): $(r.name) $(r.year)" for r in stage_releases), ", ")) *
      (isempty(active_releases) ? "; no release in this stage" :
       "; releasing in this stage: " * join(("$(r.name) $(r.year) from model day $(release_time(r) / days)" for r in active_releases), ", "))

# with every release's start and end a whole number of steps after the stage's start the 365 days are released whole
for release in active_releases, time in (release_time(release), release_time(release) + release_duration)
    isinteger((time - start_time) / 5400) ||
        @warn "the release at $(release.name) $(release.year) starts or ends $(time - start_time) s after the stage's start, not a whole " *
              "number of 5400 s steps: the step it starts or ends in is released in part"
end

#####
##### The biogeochemistry's settings: the spin-up's best setup. None is in the checkpoints
#####

# the rain ratio, mol CaCO₃ / mol C: 0.055 × clamp((T + 2) / 6, 0, 1) / (1 + (2 L)²), L the productivity ÷ its maximum
calcium_carbonate_rain_ratio = GrowthDependentRainRatio(; maximum_ratio = 0.055, growth_grazing_ratio = 2)

oxygen_phosphorus_ratio = 170.0 # mol O₂ / mol P
low_oxygen_limit = 5.0          # mmol m⁻³: remineralisation takes no O₂ at and below it, all of it from twice that

calcium_carbonate_base_length = 500.0 # m: the soft CaCO₃ dissolves over it × MARBL's factors with depth and at low O₂

calcite_saturation_threshold = 0.8 # CaCO₃ is buried where the bottom water's Ω_calcite is above it, as the spin-up

base_transfer_velocity = JRA55() # the gas transfer velocity scaled for JRA55-do's winds, in every stage

preindustrial_co2 = 284.32 # ppm, the spin-up's: the CMIP6 value of 1 January 1850 (Orr et al. 2017, §2.3)

#####
##### The burial parameters and the neritic sink's rate, which the fixed phase of the spin-up had: in no checkpoint,
##### so every job reads them, from a copy which is handed from stage to stage
#####

burial_parameters_file = joinpath(output_dir, "burial_parameters.jld2")

if !isfile(burial_parameters_file)
    source = joinpath(something(previous_dir, fixed_dir), "burial_parameters.jld2")
    isfile(source) || error("no $source for the burial parameters: " *
                            (stage == "industrial" ? "has the spin-up's fixed phase been run?" : "has the stage before been started?"))
    cp(source, burial_parameters_file)
    @info "Burial parameters copied from $source"
end

burial = jldopen(burial_parameters_file) do file
    names = ("particulate_burial_coefficient", "particulate_burial_half_saturation", "saturated_calcite_burial_fraction", "neritic_calcite_sink")
    all(name -> haskey(file, name), names) || error("$burial_parameters_file has not all of $(join(names, ", ")): is it a fixed phase's of the current scripts/pi_spinup.jl?")
    NamedTuple{Symbol.(names)}(map(name -> Float64(file[name]), names))
end

neritic_sink_rate = burial.neritic_calcite_sink # mmol CaCO₃ s⁻¹

@info "Sediment burial, fixed (from $burial_parameters_file): particulate burial coefficient $(burial.particulate_burial_coefficient), " *
      "half saturation $(burial.particulate_burial_half_saturation * 86400) mmol C m⁻² d⁻¹, saturated calcite burial fraction " *
      "$(burial.saturated_calcite_burial_fraction) where Ω_calcite > $calcite_saturation_threshold; the neritic CaCO₃ sink is " *
      "$(neritic_sink_rate * 365 * 86400 / 1e15) Tmol yr⁻¹"

#####
##### The reset state of the industrial stage's loop, and of the start of the record: the physics loop's checkpoint at
##### 12240 days, 186 days into its fourth cycle (6 July 1958), as scripts/pi_spinup.jl
#####

reset_dir   = NumericalOcean.OMIP_RESTART_DIR[] # the 1958--1968 physics loop
reset_time  = 12240days
reset_phase = reset_day * days

reset_time - 3 * loop_days * days == reset_phase || error("the reset state is not $reset_day days into its loop")

reset_checkpoint = if stage in ("industrial", "jra")
    reset_paths, reset_times = NumericalOcean.checkpoint_times(reset_dir, "orca_checkpoint")
    reset_index = findfirst(time -> abs(time - reset_time) < 1, reset_times)
    isnothing(reset_index) && error("no checkpoint with its clock at $(reset_time / days) days in $reset_dir (found $(reset_times ./ days) days)")
    reset_paths[reset_index]
else
    nothing
end

#####
##### The grid: eORCA1 with NumericalOcean's retuned straits and 100 levels
#####

grid = ORCA1(GPU())

# the ERA5 stage's forcing: a statement of its own, so that its functions exist when the statements below call them
this_stage.forcing == :era5 && include("historical_era5.jl")

# What is not said below is `forced_ocean_simulation`'s and `oaemip_biogeochemistry`'s default, which are the runs':
# the physics, the sea ice, the surface fluxes and the biogeochemistry's parameters.

# JRA55-do's atmosphere, radiation and runoff: the loop cycles as the spin-up's; the record is read once, held past its
# last record and never wrapped
time_indexing = this_stage.forcing == :loop ? Cyclical(forcing_cycle) : Clamp()

# The rivers' and icebergs' fresh water. After the record its last years are looped (historical_era5.jl)
land = this_stage.forcing == :era5 ? era5_land(grid; start_date, end_date) :
                                     default_land(grid; start_date, end_date, time_indexing)

#####
##### The biogeochemistry: the spin-up's, with the burial parameters its fixed phase had
#####

# its parameters are `Ref`s read when the kernels are compiled for the device: set here, in every job
sediment = BurialSediment(grid; calcite_saturation_threshold,
                                particulate_burial_coefficient = burial.particulate_burial_coefficient,
                                particulate_burial_half_saturation = burial.particulate_burial_half_saturation, # mmol C m⁻² s⁻¹
                                saturated_calcite_burial_fraction = burial.saturated_calcite_burial_fraction)

biogeochemistry = oaemip_biogeochemistry(grid; carbonate_replicates = replicate_count, sediment)

# The CESM2 CMIP6 aerosol deposition at its dates: the bioavailable iron into the top cell, the dust's iron dissolving
# through the column, and the dust in the scavenging mass. The series' time zero is its first month, which has to be
# the clock's zero. The industrial clock's is 28 December 1803: its series starts on 1 January 1804, 4 days late (the
# top of this file). Twelve months are in memory at a time
deposition_start = clock_start_date == firstdayofmonth(clock_start_date) ? clock_start_date : firstdayofmonth(clock_start_date) + Month(1)
deposition_dates = deposition_start : Month(1) : firstdayofmonth(stop_date) + Month(1)

@info "Aerosol deposition: CESM2's months from $deposition_start, $(deposition_start - clock_start_date) " *
      "after the clock's zero, to $(last(deposition_dates)); before 1849 and after 2015 those years'"

iron_forcing = default_iron_forcing(grid, biogeochemistry;
                                    dust              = CESMDeposition(grid, :dust;      dates = deposition_dates, time_indexing = Clamp()),
                                    surface_iron_flux = CESMDeposition(grid, :iron_flux; dates = deposition_dates, time_indexing = Clamp()))

#####
##### The rivers: the corrected river files (scripts/rivers), at their dates. Every carbonate replicate has the same
#####

river_tracers = filter(tracer -> haskey(NumericalOcean.CORRECTED_RIVER_INPUTS, NumericalOcean.replicated_tracer(tracer)),
                       required_biogeochemical_tracers(biogeochemistry))

mean_river_years = 1901:1910 # the spin-up's rivers, held before 1901

river_fluxes = transient_river_fluxes(grid, river_tracers;
                                      river_inputs = NumericalOcean.CORRECTED_RIVER_INPUTS,
                                      river_dir = NumericalOcean.corrected_river_directory(),
                                      land, clock_start_date, mean_years = mean_river_years)

# The neritic sink: the CaCO₃ the sediment cannot bury leaves the DIC and the alkalinity of every replicate at the
# surface, at the fixed phase's rate, where the spin-up's rivers bring their alkalinity (the pattern is the mean
# rivers', as it was when the rate was tuned, and does not follow the rivers through the years)
climatological_river_fluxes = default_river_fluxes(grid, biogeochemistry; land, years = mean_river_years)

neritic_sink = NeriticCalciteSink(grid, climatological_river_fluxes.Alk1.condition; rate = neritic_sink_rate)

# The releases under way in this stage, each into its replicate's alkalinity at a constant rate from its start for
# 365 days of the clock. One which is over, or not begun, has no forcing (each holds a 3-D field for its footprint)
alkalinity_releases = NamedTuple(Symbol(:Alk, release.replicate) => GaussianInjection(grid, release.center, release_time(release);
                                                                                     total_injection,
                                                                                     duration = release_duration)
                                 for release in active_releases)

#####
##### The atmosphere
#####

# The CO₂ (ppm): `pCO₂` for every replicate but the second, which the gas exchange gives `pCO₂2`. The record's months
# are dated from the clock's zero, to the month after the stage's end so that its last node is past the stop
historical_co2 = GCBCO₂(GPU(); start_date = clock_start_date, end_date = stop_date + Month(1))

atmosphere_tracers = has_preindustrial ? (; pCO₂ = historical_co2, pCO₂2 = ConstantField(preindustrial_co2)) : (; pCO₂ = historical_co2)

@info "Atmospheric CO₂: " * (has_preindustrial ? "replicate 2 $preindustrial_co2 ppm; the others " : "every replicate ") *
      "$(NumericalOcean.gcb_co2_record), deseasonalised, from $clock_start_date"

# ERA5's atmosphere, radiation and corrections in the place of JRA55-do's
era5_forcing = if this_stage.forcing == :era5
    last_record = era5_last_record(; start_date, end_date)
    stop_date > last_record + Hour(1) &&
        @warn "The stage stops on $stop_date and the last ERA5 record is $last_record: it is held from there (era5_stop_day)"

    # (; atmosphere, build_radiation, atmosphere_correction, radiation_correction)
    era5_atmosphere_and_radiation(grid; start_date, end_date, atmosphere_tracers, climatology_cycle)
else
    NamedTuple()
end

# no tracer is initialised here: every one comes from a checkpoint, below
simulation = forced_ocean_simulation(grid;
                                     biogeochemistry,
                                     age_tracer = true,
                                     atmosphere_tracers,
                                     start_date,
                                     end_date,
                                     time_indexing,
                                     land,
                                     river_fluxes,
                                     neritic_sink,
                                     iron_forcing,
                                     forcing = alkalinity_releases,
                                     biogeochemistry_interface_kwargs = (; base_transfer_velocity),
                                     T_and_S_initialisation_dataset = nothing,
                                     initialise_bgc = false,
                                     stop_time,
                                     era5_forcing...)

simulation.wall_time_limit = wall_time_limit_hours * 3600

ocean = simulation.model.ocean.model

#####
##### The physics reset (the industrial stage's, every loop; and once at the start of the record)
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
(`restore_prognostic_state!` of a `NamedTuple` of fields restores the entries the checkpoint has, so a tracer of the
model which is not in it is not touched.)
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
change of each inventory since just after the previous reset (or the start of the run), which is saved in the
checkpoints too.
"""
mutable struct PhysicsReset{I}
              checkpoint :: String
                   phase :: Float64 # s
                  period :: Float64 # s
                  resets :: Int
             inventories :: I       # global integrals to log either side of a reset
           previous_time :: Float64 # s; NaN until there is a previous state to compare with
    previous_inventories :: Vector{Float64} # mmol, just after the previous reset
end

PhysicsReset(checkpoint, phase, period, inventories) =
    PhysicsReset(checkpoint, Float64(phase), Float64(period), 0, inventories, NaN, fill(NaN, length(inventories)))

"keep the state of the model at `time` (now, or as just computed) for the next reset's drift"
function remember!(reset::PhysicsReset, time, inventories = map(global_integral, reset.inventories))
    reset.previous_time = time
    reset.previous_inventories .= values(inventories)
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
            # 12.011 g C mol⁻¹: mmol → Pg C. DIC1 has the historical CO₂'s uptake in it; DIC2's is the spin-up's drift
            startswith(string(name), "DIC") && push!(drifts, "ocean carbon ($name) $(round(change * 12.011e-18 / years, sigdigits = 3)) Pg C yr⁻¹")
            push!(drifts, "$name $(round(100 * change / reset.previous_inventories[n] / years * 100, sigdigits = 3)) % per century")
        end

        @info "Drift over the $(round(years, digits = 2)) years to reset $(reset.resets): " * join(drifts, ", ")
    end

    remember!(reset, time, after)

    return nothing
end

Oceananigans.prognostic_state(reset::PhysicsReset) = (; resets = reset.resets,
                                                        previous_time = reset.previous_time,
                                                        previous_inventories = reset.previous_inventories)

function Oceananigans.restore_prognostic_state!(reset::PhysicsReset, from)
    reset.resets = from.resets
    reset.previous_time = from.previous_time
    copyto!(reset.previous_inventories, from.previous_inventories)
    return reset
end

Oceananigans.restore_prognostic_state!(::PhysicsReset, ::Nothing) = nothing

physics_reset = if stage == "industrial"
    inventories = (; (name => Field(Integral(ocean.tracers[name])) for name in (:PO₄, :DIC1, :Alk1, :DIC2, :Alk2, :O₂))...)

    reset = PhysicsReset(reset_checkpoint, reset_phase, forcing_cycle, inventories)

    # added before the pickup, which restores its state
    add_callback!(simulation, reset, IterationInterval(1), name = :physics_reset)

    reset
else
    nothing
end

add_callback!(simulation, NaNChecker(fields = ocean.tracers[(:PO₄, :DIC1, :Fe, :Lig)], erroring = true), IterationInterval(100),
              name = :bgc_nan_checker)

#####
##### Output (scripts/historical_outputs.jl) and the checkpoints
#####

# the output asks the clock where the stage starts (which daily writers are already over). Every component's clock is
# set, with the forcing's windows loaded there: with the coupled clock alone, `restore_physics!` below would compute
# the fluxes at the stage's start from the forcing's windows at their own time zero
NumericalOcean.set_restart_clock!(simulation.model, start_time)

# where the year boundaries (the averaging windows', scripts/historical_outputs.jl, and the checkpoints') are on this
# stage's clock
window_boundary = this_stage.forcing == :loop ? nothing : this_stage.forcing == :era5 ? 0.0 : -0.5days

historical_outputs!(simulation; output_dir, filename_prefix, clock_start_date, stop_date, stage, neritic_sink, async = true,
                    window_boundary,
                    sites = [(name = release.name, year = release.year, replicate = release.replicate) for release in stage_releases])

# The industrial stage's are every loop from its start, so at every reset, as the spin-up's. The others' are on the
# year boundaries, every `checkpoint_interval`. The checkpoint at the stage's stop time, which the next stage starts
# from, is `run!`'s `checkpoint_at_end` below: the last step is cut to end on `stop_time` whatever it is, so it need
# be on no schedule
checkpointer!(simulation; output_dir, filename_prefix,
              checkpoint_interval = stage == "industrial" ? forcing_cycle : checkpoint_interval)

"within a second of `boundary + n × interval`"
on_boundary(time, boundary, interval) = abs(mod(time - boundary + interval / 2, interval) - interval / 2) < 1

"""
At a stage's iteration 0, put the checkpointer's times on the year boundaries (the schedule's initialisation has just
counted them from the stage's start; a year boundary is a whole number of steps from every stage's start). Nothing
at any other iteration, so nothing on a pickup, where the checkpoint restores the schedule.
"""
function phase_checkpoints(simulation)
    schedule = simulation.output_writers[:checkpointer].schedule

    # a pickup with another interval than the job before: the schedule is not restored (Oceananigans restores a
    # TimeInterval only if its interval is the checkpoint's) and counts from time zero
    phased = on_boundary(schedule.first_actuation_time, window_boundary, schedule.interval)
    iteration(simulation) == 0 || !phased || return nothing

    now = time(simulation)
    schedule.first_actuation_time = window_boundary + floor((now - window_boundary) / schedule.interval) * schedule.interval
    schedule.actuations = 0
    @info "Checkpoints every $(schedule.interval / 365.25days) years of 365.25 days from model day $(schedule.first_actuation_time / days) (the clock is at day $(now / days))"
    return nothing
end

isnothing(window_boundary) || add_callback!(simulation, phase_checkpoints, IterationInterval(typemax(Int)); name = :phase_checkpoints)

"""
A checkpoint where a branch leaves the main run (`branch_days`) if the checkpointer's interval leaves none there
(they are year boundaries, so with every year checkpointed this does nothing). Called every iteration. It keeps no
state: the file is the record that it was written (a pickup from that checkpoint does not write it again).
"""
function checkpoint_for_branches(simulation)
    now = time(simulation)
    any(day -> abs(now - day * days) < 1, branch_days) || return nothing
    on_boundary(now, window_boundary, simulation.output_writers[:checkpointer].schedule.interval) && return nothing # the checkpointer's own

    path = joinpath(output_dir, filename_prefix * "_checkpoint_iteration$(iteration(simulation)).jld2")

    if !isfile(path)
        Oceananigans.OutputWriters.checkpoint(simulation) # through the one checkpointer, as run!'s checkpoint_at_end
        @info "Checkpoint for the branch which starts at model day $(now / days): $path"
    end

    return nothing
end

stage == "jra" && add_callback!(simulation, checkpoint_for_branches, IterationInterval(1); name = :checkpoint_for_branches)

#####
##### The state the stage starts from
#####

"""
The checkpoint's tracers for a model with the tracers `model_names`: each of the model's from the checkpoint's own,
and a DIC or alkalinity replicate the checkpoint has not from its first replicate (`DIC1`, or the `DIC` of a run with
one carbonate system). Every tracer of either must be placed: `restore_prognostic_state!` leaves a field the
checkpoint has not as it was built (here zero: nothing is initialised) and fails on one the model has not.

With `from_control` every replicate is a copy of the checkpoint's first, whatever others the checkpoint has: a branch
leaving the main run, whose replicate 2 (the preindustrial CO₂) is not the branch's.
"""
function replicated_tracer_state(saved, model_names; from_control = false)
    sources = map(model_names) do name
        base = NumericalOcean.replicated_tracer(name) # DIC7 → DIC
        replicated = base in (:DIC, :Alk) && base != name

        haskey(saved, name) && !(from_control && replicated) && return name

        candidates = replicated ? (Symbol(base, 1), base) : ()
        n = findfirst(candidate -> haskey(saved, candidate), candidates)
        isnothing(n) && error("the checkpoint has no tracer $name and nothing to copy it from (it has $(keys(saved)))")

        return candidates[n]
    end

    unused = setdiff(keys(saved), sources)
    from_control && (unused = filter(name -> NumericalOcean.replicated_tracer(name) ∉ (:DIC, :Alk), unused))
    isempty(unused) || error("the checkpoint's tracers $unused are not the model's ($model_names)")

    copies = ["$name = $source" for (name, source) in zip(model_names, sources) if name != source]
    isempty(copies) || @info "Carbonate replicates the checkpoint has not, copied from its first: " * join(copies, ", ")

    # the same host arrays for a copy and its source: each is copied to its own field on the device
    return NamedTuple{model_names}(map(source -> saved[source], sources))
end

"""
    restore_ocean_and_sea_ice!(simulation, path)

Set the ocean and the sea ice of `simulation` to the checkpoint's (`replicated_tracer_state` for the ocean's tracers),
and `NormalizeTotalWater`'s reference to the checkpointed run's. Nothing else of the checkpoint is used: not its
output writers or other callbacks, which belong to another stage, and not the atmosphere's, the land's or the
radiation's state, which is only their clocks (and restoring them would load their forcing at the checkpoint's time,
which is outside this stage's series). The clocks are left for `set_restart_clock!`.
"""
function restore_ocean_and_sea_ice!(simulation, path; from_control = false)
    state = load_checkpoint_state(path)
    model = simulation.model

    ocean_model = model.ocean.model
    ocean_state = state.model.ocean.model
    ocean_state = merge(ocean_state, (; tracers = replicated_tracer_state(ocean_state.tracers, keys(ocean_model.tracers); from_control)))

    restore_prognostic_state!(ocean_model, ocean_state)
    restore_prognostic_state!(model.sea_ice.model, state.model.sea_ice.model)

    # The total water the ocean, sea ice and snow are held to was measured when the simulation was built, before this
    # state was there. The callback has the same generated name in every run `forced_ocean_simulation` builds
    name = findfirst(callback -> callback.func isa NormalizeTotalWater, simulation.callbacks)

    if !isnothing(name)
        normalisation = simulation.callbacks[name].func
        built = Array(normalisation.reference_water)[1]
        saved = haskey(state.callbacks, name) ? state.callbacks[name] : nothing

        if saved isa NamedTuple && haskey(saved, :func) && saved.func isa NamedTuple && haskey(saved.func, :reference_water)
            restore_prognostic_state!(normalisation, saved.func)
            @info "Total water reference: the checkpoint's $(saved.func.reference_water) m³ (as built, $built)"
        else
            @warn "The checkpoint has no total water reference under the callback $name: kept as built, $built m³"
        end
    end

    return nothing
end

"the checkpoint of the stage `name` in `directory` whose clock reads `time` (s on that stage's clock): refused if there is none"
function checkpoint_at(directory, prefix, time, name)
    isdir(directory) || error("the $name stage's directory $directory does not exist")

    # the stage may be running and writing one now (a branch starts while jra runs): a file which cannot be read is
    # passed over, so `NumericalOcean.checkpoint_times`, which reads every one, is not used
    regex = Regex("^" * prefix * "_checkpoint_iteration[0-9]+\\.jld2\$")
    paths = [joinpath(directory, file) for file in readdir(directory) if occursin(regex, file)]
    times = map(paths) do path
        try
            jldopen(file -> NumericalOcean.checkpointed_time(file["simulation/model/clock"]), path, "r")
        catch
            @warn "Could not read the clock of $path (is it being written?): passed over"
            NaN
        end
    end

    n = findlast(t -> abs(t - time) < 1, times)

    isnothing(n) &&
        error("the $name stage has no checkpoint at model day $(time / days), where this one starts: it has them at days " *
              "$(sort(filter(isfinite, times)) ./ days). Run it that far")

    return paths[n]
end

"the latest checkpoint of the spin-up's fixed phase written at a reset: its path and model time"
function fixed_checkpoint()
    paths, times = NumericalOcean.checkpoint_times(fixed_dir, fixed_prefix * "_checkpoint")
    since_reset(time) = abs(mod(time - reset_phase + forcing_cycle / 2, forcing_cycle) - forcing_cycle / 2)
    n = findlast(time -> since_reset(time) < 1, times)
    isnothing(n) && error("no checkpoint of $fixed_dir was written at a reset (model day 186 + 4018 n): $(times ./ days) days")
    return paths[n], times[n]
end

pickup = any(file -> startswith(file, filename_prefix * "_checkpoint_iteration"), readdir(output_dir))

if pickup
    # the whole simulation (model, clock, output writers, callbacks), with the writers set to append
    set!(simulation; checkpoint = :latest)

    # daily writers which the checkpointed run had already taken off (their five years over) were built again above,
    # and are not in the checkpoint: off again before their files are prepared, or their later parts are set aside
    # and a record is appended before the callback's next day
    haskey(simulation.callbacks, :end_daily_outputs) && simulation.callbacks[:end_daily_outputs].func(simulation)

    prepare_output_for_pickup!(simulation)

    # the checkpoints' phase, if the checkpoint's schedule was not taken
    isnothing(window_boundary) || phase_checkpoints(simulation)

    # a reset due at the checkpoint's time and not yet made (the checkpoint was written before it)
    isnothing(physics_reset) || physics_reset(simulation)
else
    if stage == "industrial"
        path, fixed_time = fixed_checkpoint()
        @info "Starting from the spin-up's fixed phase: $path (model day $(fixed_time / days) of that run), its one carbonate system in both replicates"
    else
        previous = stages[this_stage.previous]

        # the two stages' clocks may differ, their dates may not: this stage's start on the clock of the one before,
        # which is that stage's end, or for a branch leaving the main run one of the days it leaves a checkpoint on
        previous_time = NumericalOcean.period_to_seconds(stage_date(this_stage, start_time) - previous.clock_start)

        previous_time == previous.stop_day * days || (leaving_main && previous_time / days in branch_days) ||
            error("$stage starts on $(stage_date(this_stage, start_time)), not where $(this_stage.previous) stops or leaves a checkpoint for it")

        path = checkpoint_at(previous_dir, filename_prefix, previous_time, this_stage.previous)
        @info "Starting from the $(this_stage.previous) stage's checkpoint at its model day $(previous_time / days): $path ($(stage_date(this_stage, start_time)))"
    end

    restore_ocean_and_sea_ice!(simulation, path; from_control = leaving_main)

    # the reset physics under those tracers: the loop's first state, and the record's
    isnothing(reset_checkpoint) || restore_physics!(simulation.model, reset_checkpoint)

    # every clock to the stage's start and iteration 0, and the forcing's windows loaded there
    NumericalOcean.set_restart_clock!(simulation.model, start_time)
    simulation.initialized = false

    # the industrial stage's first loop drifts from this state
    isnothing(physics_reset) || remember!(physics_reset, Float64(start_time))
end

#####
##### Run
#####

checkpoint_file() = joinpath(output_dir, filename_prefix * "_checkpoint_iteration$(iteration(simulation)).jld2")

if time(simulation) ≥ stop_time - 1
    @info "Stage $stage is complete: the latest checkpoint is at its stop time, model day $(time(simulation) / days). Nothing to run"
else
    # A new stage's schedules (the output's windows above all) are made from iteration 0 and the stage's start time
    pickup || (iteration(simulation) == 0 && time(simulation) == start_time) ||
        error("a new stage must start at iteration 0 and model day $(start_time / days), not iteration $(iteration(simulation)) and day $(time(simulation) / days)")

    try
        run!(simulation; checkpoint_at_end = true)
    finally
        flush_output!(simulation) # write anything still queued
    end

    if abs(time(simulation) - stop_time) < 1 && isfile(checkpoint_file())
        @info "Stage $stage is complete at model day $(time(simulation) / days), $(stage_date(this_stage, time(simulation))): the next stage starts from $(checkpoint_file())"
    elseif time(simulation) < stop_time - 1
        @info "Stage $stage stopped at model day $(time(simulation) / days) of $(stop_time / days): submit it again to carry on"
    else
        @warn "Stage $stage ended at model day $(time(simulation) / days) with its stop time at $(stop_time / days), or without " *
              "$(checkpoint_file()): the next stage will not start from it"
    end
end
