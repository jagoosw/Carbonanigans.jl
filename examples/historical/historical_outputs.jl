# The output of the historical run (scripts/historical.jl, which includes this file): what the OAEMIP Tier 1
# protocol's Tables S1 and S2 ask for (protocol.pdf, supplement S3) and what the Global Carbon Budget needs
# (notes/gcb_required_outputs.md), on the native grid. The regridding to 1° × 1° netCDF is done afterwards.
#
# Averaging windows. A "month" is the average year split into twelve, 365.25 days / 12 = 30.4375 days (487 steps of
# 5400 s), and a "year" 365.25 days, so the windows do not drift against the calendar (Jago, 29 November; the
# protocol's readme asks only that the choice is stated). On the 1958 clock the windows' boundaries are at
# n × 365.25 − 0.5 days (0 to 18 hours before each 1 January: see `PhaseWindows` below), and each stage stops on one.
# A record's time is its window's END; the record with key 0 of a stage's first file is the instantaneous start, not
# a mean, and is dropped when the files are read.
#
# Precision. The protocol asks for double precision in everything the alkalinity release changes and single in what
# only the control gives. Here every carbonate system replicate's fields (surface and 3-D) and the global integrals
# are Float64; the physics, the gas exchange's coefficients and the fields the replicates share are Float32.
#
# What the replicates share. The biology does not see the carbonate chemistry, so PO₄, the productivity, the CaCO₃
# formation and the CaCO₃ and organic exports are the same for every replicate and are saved once. The protocol lists
# po4os, intcalc, epcalc100 and epcalc1000 as "OAE + Control": the OAE files are copies of the control's.
#
# Files (<prefix> is `filename_prefix`; "monthly" and "annual" are the windows above):
#
#   <prefix>_carbonate_surface_<n>   replicate n, monthly, Float64, the surface cell:
#       fgco2        mmol C m⁻² s⁻¹, the air–sea CO₂ flux, POSITIVE INTO THE OCEAN, with the ice cover's (1 − fice) in
#                    it (the model's own flux, k ([CO₂]water − [CO₂]air) (1 − fice), is positive out: the sign is turned)
#       spco2        µatm, the surface pCO₂ (fCO₂ ÷ the fugacity coefficient at the atmosphere's pressure)
#       sfco2        µatm, the surface fCO₂ (what GCB asks for)
#       phos         the pH on the total scale: the one the gas exchange stores each step
#       dissicos, talkos   mmol m⁻³ and meq m⁻³
#       omegacalc, omegaarag   the saturation states of calcite and aragonite
#       gammadissicos, gammatalkos   ∂ ln pCO₂ / ∂ ln DIC and ∂ ln pCO₂ / ∂ ln Alk, by central differences of ± 10⁻⁴
#   <prefix>_carbonate_fields_<n>    replicate n, Float64, 3-D: dissic, talk. Monthly once there is a release
#                                    (`sites` not empty), annual before
#   <prefix>_carbonate_integrals     every replicate, monthly, Float64: fgco2_glob<n> (mmol C s⁻¹, positive into the
#                                    ocean), dissic_glob<n> (mmol), talk_glob<n> (meq)
#   <prefix>_control_surface         monthly, Float32, the surface cell:
#       Kw           m s⁻¹, the piston velocity k₆₆₀(u₁₀) √(660 / Sc), WITHOUT the ice cover (fice is siconc below)
#       alpha        mol kg⁻¹ atm⁻¹, the CO₂ solubility K₀ (Weiss 1974) of the carbon chemistry
#       pco2atm      µatm, replicate 1's: xCO₂ × sea level pressure × (1 − pH₂O), pH₂O of Weiss and Price (1980)
#       pco2atm<m>   the same for each replicate m with an atmospheric CO₂ of its own (2, the preindustrial one)
#       thetaos      °C, the potential temperature the gas exchange uses (the model's T is Conservative Temperature)
#       sos          the practical salinity the gas exchange uses (the model's S is Absolute Salinity)
#       po4os        mmol m⁻³
#   <prefix>_physics_fields_monthly  monthly, Float32, 3-D, only once there is a release: to, so (Conservative
#                                    Temperature and Absolute Salinity: thetao and so are converted at the regridding),
#                                    uo, vo, wo
#   <prefix>_calcium_carbonate_intcalc, _epcalc100, _epcalc1000 (a file each)
#                                    monthly, Float32: intcalc (the column's CaCO₃ formation), epcalc100 and
#                                    epcalc1000 (the CaCO₃ sinking through the faces nearest 100 and 1000 m), all
#                                    mmol CaCO₃ m⁻² s⁻¹
#   <prefix>_daily_carbonate_<n>     daily, Float64, for the control and each release's replicates until five years
#                                    after the release starts: fgco2, spco2, dissicos, talkos (Table S2)
#   <prefix>_daily_control           daily, Float32, while any release is in its first five years: Kw, alpha, pco2atm,
#                                    thetaos, sos
#   <prefix>_daily_mld               daily, Float32, for the same years: mld
#
# and, unchanged, NumericalOcean's and OAEMIP's own writers, which the plotting scripts read: <prefix>_surface (tos,
# sos, mlotst the mixed layer depth by the 0.03 kg m⁻³ criterion, siconc the ice cover the gas exchange uses, ...),
# <prefix>_fields and <prefix>_bgc_fields (annual 3-D, Float32), <prefix>_averages, <prefix>_bgc_surfaces,
# <prefix>_bgc_integrals (annual), <prefix>_bgc_exports, the sediment's, and the age and the ligand.
#
# Not provided: chlos, no3os and sios (the model has no chlorophyll, nitrate or silicate), and talktracer (Jago: not
# doing it).
#
# NOT YET RUN. Every kernel below follows one that runs in NumericalOcean's `oaemip_diagnostics!` or in
# src/sediment.jl, but this file has only been parsed.

using Oceananigans: fields
using Oceananigans.Grids: znodes
using Oceananigans.Architectures: on_architecture
using Oceananigans.Biogeochemistry: biogeochemical_auxiliary_fields
using JLD2: ZstdFilter
using NumericalEarth.Diagnostics: MixedLayerDepthField
using OceanBioME.Models.GasExchangeModel: surface_value
using OceanBioME.Models.CarbonChemistryModel: silicate_concentration, phosphate_concentration, calcium_carbonate_saturation,
                                              KSP_aragonite
using NumericalOcean: carbonate_replicates, add_output_writer!
using Oceananigans.OutputWriters: WindowedTimeAverage, AveragedTimeInterval, JLD2Writer
using Oceananigans.Utils: TimeInterval

const MODEL_YEAR  = 365.25days
const MODEL_MONTH = MODEL_YEAR / 12

"the averaging schedule of every writer here (a new one each: a schedule is not shared between writers)"
averaged(interval) = AveragedTimeInterval(interval)

#####
##### The phase of the windows. An `AveragedTimeInterval` counts its windows from the time of the stage's iteration 0
##### and has no phase of its own, and 1 January 2020, where the JRA55-do record ends (day 22645 of the 1958 clock),
##### is 62 × 365.25 − 0.5 days: so the windows of the stages on the 1958 clock are put on −0.5 days + n × the
##### interval, the stages stop and start on those boundaries (historical.jl's table), and no window is cut at a
##### restart. Only the first window of a stage which starts off a boundary (6 July 1958) is not whole: its first
##### sample stands for the part before the start. Worked out and tested on a small CPU model by a research agent
##### (29 November 2026); not yet run in the coupled model or through `AsyncJLD2Writer`.
#####

"""
    PhaseWindows(boundaries, split_boundary, split_delay)

A callback for a stage's iteration 0, after the schedules are initialised and before the first output: it puts the
windows of every `JLD2Writer` (in an `AsyncJLD2Writer` or not) whose averaging interval is a key of `boundaries` on
`boundaries[interval] + n × interval` (s of the model clock), and every `TimeInterval` file splitting on
`split_boundary + n × its interval + split_delay`, so that the record written on a boundary, the mean of the window
which ends there, stays in its own period's file. It does nothing on a pickup: the checkpoint has the phased schedules.
"""
struct PhaseWindows
    boundaries :: Dict{Float64, Float64}
    split_boundary :: Float64
    split_delay :: Float64
end

Oceananigans.prognostic_state(::PhaseWindows) = nothing
# (::PhaseWindows, ::Any) would be ambiguous with Oceananigans' (obj, ::Nothing), which is what a pickup calls
Oceananigans.restore_prognostic_state!(::PhaseWindows, ::Nothing) = nothing

"the last time of `boundary + n × interval` at or before `time`"
last_boundary(time, boundary, interval) = boundary + floor((time - boundary) / interval) * interval

function (phase::PhaseWindows)(simulation)
    clock = simulation.model.clock
    clock.iteration == 0 || return nothing

    for (name, wrapped) in simulation.output_writers
        writer = hasproperty(wrapped, :writer) ? wrapped.writer : wrapped # an AsyncJLD2Writer shares its writer's schedule
        writer isa JLD2Writer || continue

        averages = [output for output in values(writer.outputs)
                    if output isa WindowedTimeAverage && output.schedule isa AveragedTimeInterval]

        if !isempty(averages)
            interval = first(averages).schedule.interval

            if haskey(phase.boundaries, interval)
                start = last_boundary(clock.time, phase.boundaries[interval], interval)

                for schedule in (writer.schedule, (average.schedule for average in averages)...)
                    schedule.first_actuation_time = start
                    schedule.actuations = 0
                end

                @info "Output $name: windows of $(interval / days) days, the first from day $(start / days) (the clock is at day $(clock.time / days))"
            else
                @warn "Output $name: its windows of $(interval / days) days are not phased (no boundary for that interval)"
            end
        end

        splitting = writer.file_splitting

        if splitting isa TimeInterval && splitting.interval isa Number
            splitting.first_actuation_time = last_boundary(clock.time, phase.split_boundary, splitting.interval) + phase.split_delay
            splitting.actuations = 0
        end
    end

    return nothing
end

#####
##### The carbonate system at the surface. `fields` has the gas exchange's potential temperature and practical
##### salinity as T and S, as NumericalOcean's `oaemip_diagnostics!` passes them; `pH` is the gas exchange's stored
##### total pH of the last step
#####

@inline surface_tracer(i, j, k, grid, c) = @inbounds c[i, j, k]

@inline downward_flux(i, j, k, grid, flux) = @inbounds -flux[i, j, 1]

@inline surface_fugacity(i, j, k, grid, cc, DIC, fields, pH) =
    @inbounds cc(; DIC = DIC[i, j, k], T = fields.T[i, j, k], S = fields.S[i, j, k], pH = pH[i, j, 1], output = Val(:fCO₂))

@inline surface_partial_pressure(i, j, k, grid, cc, DIC, fields, pH, pressure, clock) =
    @inbounds cc(; DIC = DIC[i, j, k], T = fields.T[i, j, k], S = fields.S[i, j, k], pH = pH[i, j, 1],
                   atmospheric_pressure = surface_value(pressure, i, j, grid, clock), output = Val(:pCO₂))

@inline stored_surface_pH(i, j, k, grid, pH) = @inbounds pH[i, j, 1]

@inline calcite_saturation(i, j, k, grid, cc, DIC, Alk, fields, pH) =
    @inbounds calcium_carbonate_saturation(cc; DIC = DIC[i, j, k], Alk = Alk[i, j, k], T = fields.T[i, j, k], S = fields.S[i, j, k],
                                               pH = pH[i, j, 1], phosphate = phosphate_concentration(grid, i, j, k, fields))

# Ω is [Ca²⁺][CO₃²⁻] / KSP, so the aragonite's is the calcite's × the ratio of the two solubility products
@inline function aragonite_saturation(i, j, k, grid, cc, aragonite, DIC, Alk, fields, pH)
    Tk = @inbounds fields.T[i, j, k] + 273.15
    S  = @inbounds fields.S[i, j, k]

    return calcite_saturation(i, j, k, grid, cc, DIC, Alk, fields, pH) *
           cc.calcium_carbonate_solubility(Tk, S; P = nothing) / aragonite(Tk, S; P = nothing)
end

# ∂ ln fCO₂ / ∂ ln DIC (`dDIC` = 1, `dAlk` = 0) or / ∂ ln Alk (0, 1): two solves from the stored pH
@inline function buffer_factor(i, j, k, grid, cc, DIC, Alk, fields, pH, dDIC, dAlk)
    ε = convert(eltype(grid), 1e-4)

    @inbounds begin
        C, A = DIC[i, j, k], Alk[i, j, k]
        T, S = fields.T[i, j, k], fields.S[i, j, k]
        pH⁻ = pH[i, j, 1]
    end

    initial_pH_guess = ifelse((pH⁻ > 0) & (pH⁻ < 14), pH⁻, convert(typeof(C), 8))
    silicate  = silicate_concentration(grid, i, j, k, fields)
    phosphate = phosphate_concentration(grid, i, j, k, fields)

    upper = cc(; DIC = C * (1 + ε * dDIC), Alk = A * (1 + ε * dAlk), T, S, silicate, phosphate, initial_pH_guess, output = Val(:fCO₂))
    lower = cc(; DIC = C * (1 - ε * dDIC), Alk = A * (1 - ε * dAlk), T, S, silicate, phosphate, initial_pH_guess, output = Val(:fCO₂))

    return log(upper / lower) / log((1 + ε) / (1 - ε))
end

#####
##### The gas exchange's coefficients, from the exchange's own parts (OceanBioME's `GasExchange`)
#####

@inline piston_velocity(i, j, k, grid, exchange, fields, clock) =
    @inbounds exchange.transfer_velocity(surface_value(exchange.wind_speed, i, j, grid, clock), fields.T[i, j, k], fields.S[i, j, k])

@inline carbon_dioxide_solubility(i, j, k, grid, cc, fields) = @inbounds cc.solubility(fields.T[i, j, k] + 273.15, fields.S[i, j, k])

# the saturated water vapour pressure over sea water, atm (Weiss and Price 1980, equation 10)
@inline function vapour_pressure(T, S)
    Tk = (T + 273.15) / 100
    return exp(24.4543 - 67.4509 / Tk - 4.8489 * log(Tk) - 0.000544 * S)
end

# µatm: the dry air mole fraction (ppm) × the sea level pressure (atm) × the dry share of the saturated air
@inline atmospheric_partial_pressure(i, j, k, grid, air, fields, clock) =
    @inbounds surface_value(air.mole_fraction, i, j, grid, clock) * surface_value(air.atmospheric_pressure, i, j, grid, clock) *
              (1 - vapour_pressure(fields.T[i, j, k], fields.S[i, j, k]))

center_operation(f, grid, args...) = KernelFunctionOperation{Center, Center, Center}(f, grid, args...)

"""
    replicate_surface_outputs(replicate, simulation, chemistry_fields)

The surface outputs of one carbonate system `replicate` (an entry of `carbonate_replicates`), and its exchange.
"""
function replicate_surface_outputs(replicate, simulation, chemistry_fields)
    ocean = simulation.model.ocean.model
    grid  = ocean.grid

    exchange = simulation.model.interfaces.properties[replicate.DIC]
    water = exchange.water_concentration
    cc = water.carbon_chemistry
    pH = water.pH
    isnothing(pH) && error("the gas exchange of $(replicate.DIC) stores no surface pH (warm_start = false): the surface outputs need it")

    DIC, Alk = ocean.tracers[replicate.DIC], ocean.tracers[replicate.Alk]

    # the gas exchange alone, mmol C m⁻² s⁻¹, positive out of the ocean (NumericalEarth's `compute_gas_exchange!`)
    flux = simulation.model.interfaces.net_fluxes.ocean[replicate.DIC]
    pressure = exchange.air_concentration.atmospheric_pressure
    aragonite = KSP_aragonite(eltype(grid))

    outputs = (fgco2 = center_operation(downward_flux, grid, flux),
               spco2 = center_operation(surface_partial_pressure, grid, cc, DIC, chemistry_fields, pH, pressure, ocean.clock),
               sfco2 = center_operation(surface_fugacity, grid, cc, DIC, chemistry_fields, pH),
               phos  = center_operation(stored_surface_pH, grid, pH),
               dissicos = center_operation(surface_tracer, grid, DIC),
               talkos   = center_operation(surface_tracer, grid, Alk),
               omegacalc = center_operation(calcite_saturation, grid, cc, DIC, Alk, chemistry_fields, pH),
               omegaarag = center_operation(aragonite_saturation, grid, cc, aragonite, DIC, Alk, chemistry_fields, pH),
               gammadissicos = center_operation(buffer_factor, grid, cc, DIC, Alk, chemistry_fields, pH, 1, 0),
               gammatalkos   = center_operation(buffer_factor, grid, cc, DIC, Alk, chemistry_fields, pH, 0, 1))

    return outputs, exchange
end

"""
    historical_outputs!(simulation; output_dir, filename_prefix, clock_start_date, stop_date, sites, stage, neritic_sink, async = true)

Add every output writer of the historical run (see the top of this file). `clock_start_date` is the date of the
clock's zero and `stop_date` the stage's last; `sites` is the releases whose replicates the stage carries, each
`(name, year, replicate)`. Call it before the checkpointer.
"""
function historical_outputs!(simulation; output_dir, filename_prefix, clock_start_date, stop_date, sites, stage,
                             neritic_sink = nothing,
                             async = true,
                             monthly = MODEL_MONTH,
                             annual = MODEL_YEAR,
                             daily = 1days,
                             daily_years = 5,
                             file_splitting_interval = MODEL_YEAR,
                             # s on the stage's clock of one boundary of the monthly and annual windows: −0.5 days on
                             # the 1958 clock (see `PhaseWindows`), 0 on the ERA5 stage's (zero on 1 January 2020);
                             # `nothing` leaves the windows counted from the stage's start (the industrial stage)
                             window_boundary = stage == "industrial" ? nothing : endswith(stage, "era5") ? 0.0 : -0.5days,
                             daily_boundary = 0.0) # the daily means run from midnight

    ocean = simulation.model.ocean.model
    grid  = ocean.grid
    Nz    = size(grid, 3)
    bgc   = ocean.biogeochemistry.underlying_biogeochemistry
    interface = simulation.model.interfaces.properties

    releasing = !isempty(sites)
    splitting() = TimeInterval(file_splitting_interval) # one each: a writer does not copy its file splitting
    seconds(date) = Dates.value(Dates.Millisecond(date - clock_start_date)) / 1000

    @info "Historical outputs, stage $stage: months of $(monthly / days) days and years of $(annual / days) days from $clock_start_date; " *
          "3-D DIC and alkalinity $(releasing ? "monthly" : "annual"), Float64; releases: " *
          (releasing ? join(("$(site.name) $(site.year) → replicate $(site.replicate)" for site in sites), ", ") : "none")

    #####
    ##### The writers the plotting scripts read, as scripts/pi_spinup.jl has them
    #####

    omip_diagnostics!(simulation; async, output_dir, filename_prefix,
                      field_mean_interval = monthly,
                      surface_averaging_interval = monthly,
                      field_averaging_interval = annual,
                      file_splitting_interval)

    oaemip_diagnostics!(simulation; async, output_dir, filename_prefix,
                        surface_averaging_interval = monthly,
                        field_averaging_interval = annual,
                        file_splitting_interval)

    sediment_diagnostics!(simulation; async, output_dir, filename_prefix, neritic_sink,
                          averaging_interval = monthly,
                          file_splitting_interval)

    for (name, tracer) in pairs((age = ocean.tracers.age, Lig = ocean.tracers.Lig))
        writer = JLD2Writer(ocean, NamedTuple{(name,)}((tracer,));
                            including = Symbol[],
                            schedule = averaged(annual),
                            dir = output_dir,
                            filename = filename_prefix * "_" * (name == :age ? "age" : "ligand"),
                            file_splitting = splitting(),
                            overwrite_files = true,
                            jld2_kw = Dict(:compress => ZstdFilter()))

        add_output_writer!(simulation, name == :age ? :age : :ligand, writer; async)
    end

    #####
    ##### Each replicate's carbonate system
    #####

    # the potential temperature and practical salinity the gas exchange is computed with
    chemistry_fields = merge(fields(ocean), (T = simulation.model.interfaces.exchanger.ocean.state.T,
                                             S = interface.gas_exchange_state.practical_salinity))

    replicates = carbonate_replicates(bgc.inorganic_carbon)
    number(replicate) = isempty(replicate.suffix) ? "1" : replicate.suffix

    surface_outputs = Dict{String, Any}()
    exchanges = Dict{String, Any}()

    for replicate in replicates
        n = number(replicate)
        surface_outputs[n], exchanges[n] = replicate_surface_outputs(replicate, simulation, chemistry_fields)

        writer = JLD2Writer(ocean, surface_outputs[n];
                            indices = (:, :, Nz),
                            including = Symbol[],
                            array_type = Array{Float64},
                            schedule = averaged(monthly),
                            dir = output_dir,
                            filename = filename_prefix * "_carbonate_surface_" * n,
                            file_splitting = splitting(),
                            overwrite_files = true,
                            jld2_kw = Dict(:compress => ZstdFilter()))

        add_output_writer!(simulation, Symbol(:carbonate_surface_, n), writer; async)

        writer = JLD2Writer(ocean, (dissic = ocean.tracers[replicate.DIC], talk = ocean.tracers[replicate.Alk]);
                            including = Symbol[],
                            array_type = Array{Float64},
                            schedule = averaged(releasing ? monthly : annual),
                            dir = output_dir,
                            filename = filename_prefix * "_carbonate_fields_" * n,
                            file_splitting = splitting(),
                            overwrite_files = true,
                            jld2_kw = Dict(:compress => ZstdFilter()))

        add_output_writer!(simulation, Symbol(:carbonate_fields_, n), writer; async)
    end

    # the global flux and inventories of every replicate, monthly: the releases are ~1e-6 of the inventories, so double
    integrals = mapreduce(merge, replicates) do replicate
        n = number(replicate)
        flux = simulation.model.interfaces.net_fluxes.ocean[replicate.DIC]

        NamedTuple{(Symbol(:fgco2_glob, n), Symbol(:dissic_glob, n), Symbol(:talk_glob, n))}(
            (Integral(KernelFunctionOperation{Center, Center, Nothing}(downward_flux, grid, flux)),
             Integral(ocean.tracers[replicate.DIC]),
             Integral(ocean.tracers[replicate.Alk])))
    end

    writer = JLD2Writer(ocean, integrals;
                        including = Symbol[],
                        array_type = Array{Float64},
                        schedule = averaged(monthly),
                        dir = output_dir,
                        filename = filename_prefix * "_carbonate_integrals",
                        file_splitting = splitting(),
                        overwrite_files = true)

    add_output_writer!(simulation, :carbonate_integrals, writer; async)

    #####
    ##### What only the control gives: the gas exchange's coefficients and the surface the chemistry sees
    #####

    control = exchanges["1"]
    control_chemistry = control.water_concentration.carbon_chemistry

    # the atmospheric pCO₂ of replicate 1 and of each replicate whose mole fraction is not replicate 1's
    own_atmosphere = filter(replicate -> exchanges[number(replicate)].air_concentration.mole_fraction !== control.air_concentration.mole_fraction,
                            collect(replicates))

    atmospheric = merge((; pco2atm = center_operation(atmospheric_partial_pressure, grid, control.air_concentration, chemistry_fields, ocean.clock)),
                        NamedTuple(Symbol(:pco2atm, number(replicate)) =>
                                       center_operation(atmospheric_partial_pressure, grid, exchanges[number(replicate)].air_concentration,
                                                        chemistry_fields, ocean.clock)
                                   for replicate in own_atmosphere))

    coefficients = (Kw      = center_operation(piston_velocity, grid, control, chemistry_fields, ocean.clock),
                    alpha   = center_operation(carbon_dioxide_solubility, grid, control_chemistry, chemistry_fields),
                    thetaos = center_operation(surface_tracer, grid, chemistry_fields.T),
                    sos     = center_operation(surface_tracer, grid, chemistry_fields.S))

    writer = JLD2Writer(ocean, merge(coefficients, atmospheric, (; po4os = center_operation(surface_tracer, grid, ocean.tracers.PO₄)));
                        indices = (:, :, Nz),
                        including = Symbol[],
                        schedule = averaged(monthly),
                        dir = output_dir,
                        filename = filename_prefix * "_control_surface",
                        file_splitting = splitting(),
                        overwrite_files = true,
                        jld2_kw = Dict(:compress => ZstdFilter()))

    add_output_writer!(simulation, :control_surface, writer; async)

    if releasing
        u, v, w = ocean.velocities

        writer = JLD2Writer(ocean, (to = ocean.tracers.T, so = ocean.tracers.S, uo = u, vo = v, wo = w);
                            including = Symbol[],
                            schedule = averaged(monthly),
                            dir = output_dir,
                            filename = filename_prefix * "_physics_fields_monthly",
                            file_splitting = splitting(),
                            overwrite_files = true,
                            jld2_kw = Dict(:compress => ZstdFilter()))

        add_output_writer!(simulation, :physics_fields_monthly, writer; async)
    end

    #####
    ##### The calcium carbonate, which every replicate shares: its formation in the column and what sinks through
    ##### 100 and 1000 m (as scripts/pi_spinup.jl's, monthly)
    #####

    precipitation = OceanBioME.Models.NutrientsPlanktonDetritusModels.InorganicCarbonModels.biological_calcium_carbonate_precipitation
    auxiliary_fields = biogeochemical_auxiliary_fields(ocean.biogeochemistry)

    intcalc = Field(Integral(center_operation(precipitation, grid, bgc.plankton, bgc, fields(ocean), auxiliary_fields), dims = 3))

    sinking = bgc.inorganic_carbon.sinking.flux
    sinking_CaCO₃ = sinking.soft_CaCO₃ + sinking.hard_CaCO₃
    z_faces = on_architecture(CPU(), znodes(bgc.detritus.sinking.flux.POP))

    for (name, indices, outputs) in ((:intcalc, (:, :, 1), (; intcalc)),
                                     (:epcalc100,  (:, :, findmin(abs, z_faces .+ 100)[2]),  (; epcalc100  = sinking_CaCO₃)),
                                     (:epcalc1000, (:, :, findmin(abs, z_faces .+ 1000)[2]), (; epcalc1000 = sinking_CaCO₃)))

        writer = JLD2Writer(ocean, outputs;
                            indices,
                            including = Symbol[],
                            schedule = averaged(monthly),
                            dir = output_dir,
                            filename = filename_prefix * "_calcium_carbonate_" * string(name),
                            file_splitting = splitting(),
                            overwrite_files = true,
                            jld2_kw = Dict(:compress => ZstdFilter()))

        add_output_writer!(simulation, Symbol(:calcium_carbonate_, name), writer; async)
    end

    #####
    ##### Table S2: daily surface output for the first `daily_years` of each release, of its replicates and the control
    #####

    # the time each daily writer ends at: a release's replicates `daily_years` after it starts, the control with the last
    daily_ends = Dict{String, Float64}(string(site.replicate) => seconds(DateTime(site.year + daily_years, 1, 1)) for site in sites)
    releasing && (daily_ends["1"] = maximum(values(daily_ends)))

    stage_start = simulation.model.clock.time # before a pickup: a picked-up job drops the ended writers at its first step
    daily_names = Dict{Symbol, Float64}()

    for (n, ending) in daily_ends
        ending > stage_start || continue

        outputs = surface_outputs[n][(:fgco2, :spco2, :dissicos, :talkos)]

        writer = JLD2Writer(ocean, outputs;
                            indices = (:, :, Nz),
                            including = Symbol[],
                            array_type = Array{Float64},
                            schedule = averaged(daily),
                            dir = output_dir,
                            filename = filename_prefix * "_daily_carbonate_" * n,
                            file_splitting = splitting(),
                            overwrite_files = true,
                            jld2_kw = Dict(:compress => ZstdFilter()))

        add_output_writer!(simulation, Symbol(:daily_carbonate_, n), writer; async)
        daily_names[Symbol(:daily_carbonate_, n)] = ending
    end

    if releasing && daily_ends["1"] > stage_start
        writer = JLD2Writer(ocean, merge(coefficients, (; pco2atm = atmospheric.pco2atm));
                            indices = (:, :, Nz),
                            including = Symbol[],
                            schedule = averaged(daily),
                            dir = output_dir,
                            filename = filename_prefix * "_daily_control",
                            file_splitting = splitting(),
                            overwrite_files = true,
                            jld2_kw = Dict(:compress => ZstdFilter()))

        add_output_writer!(simulation, :daily_control, writer; async)
        daily_names[:daily_control] = daily_ends["1"]

        # the mixed layer depth in a writer of its own with no `indices`, as the monthly mlotst of production: with
        # (:, :, Nz) its field, which has no vertical dimension, becomes a windowed view, which nothing has run on a GPU
        mld = MixedLayerDepthField(ocean.buoyancy, grid, ocean.tracers)

        writer = JLD2Writer(ocean, (; mld);
                            including = Symbol[],
                            schedule = averaged(daily),
                            dir = output_dir,
                            filename = filename_prefix * "_daily_mld",
                            file_splitting = splitting(),
                            overwrite_files = true,
                            jld2_kw = Dict(:compress => ZstdFilter()))

        add_output_writer!(simulation, :daily_mld, writer; async)
        daily_names[:daily_mld] = daily_ends["1"]
    end

    # a daily writer is taken off the simulation once its five years are over (its queued writes first)
    if !isempty(daily_names)
        function end_daily_outputs(simulation)
            for (name, ending) in daily_names
                # after `ending`, not at it: a callback runs before the writers, which have the last day's record to write
                if haskey(simulation.output_writers, name) && simulation.model.clock.time > ending
                    flush_output!(simulation)

                    # its averages too, which the simulation would go on computing every step (they are its
                    # diagnostics once it is initialised) and saving in every checkpoint
                    wrapped = simulation.output_writers[name]
                    outputs = values((hasproperty(wrapped, :writer) ? wrapped.writer : wrapped).outputs)

                    for (key, diagnostic) in collect(pairs(simulation.diagnostics))
                        any(output -> output === diagnostic, outputs) && delete!(simulation.diagnostics, key)
                    end

                    delete!(simulation.output_writers, name)
                    @info "Daily output $name ended at model day $(simulation.model.clock.time / days)"
                end
            end

            return nothing
        end

        add_callback!(simulation, end_daily_outputs, TimeInterval(daily), name = :end_daily_outputs)
    end

    # the windows' phase, set once at the stage's iteration 0 (every writer above; add any other writer before this call)
    if !isnothing(window_boundary)
        boundaries = Dict{Float64, Float64}(monthly => window_boundary, annual => window_boundary, daily => daily_boundary)
        simulation.callbacks[:phase_windows] = Callback(PhaseWindows(boundaries, window_boundary, 1.0), IterationInterval(typemax(Int)))
    end

    return nothing
end
