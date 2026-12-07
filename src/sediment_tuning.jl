using Oceananigans: Oceananigans, Integral, Field, interior, prognostic_state, restore_prognostic_state!
using Oceananigans.Fields: compute!
using Oceananigans.Units: days
using Oceananigans.Utils: prettytime

# Tunes the `BurialSediment` online so that the constrained tracers are conserved against the rivers in steady
# state (DIC is not constrained: with prescribed atmospheric CO₂ the residual outgasses):
#
#   phosphorus:  B_P = PO₄_river + DOP_river
#
#   alkalinity:  biology conserves Alk + R_AlkP PO₄ (uptake removes 1 PO₄ and adds R_AlkP = N:P + 1 Alk, and
#                remineralisation reverses it), and so does organic burial, so with steady PO₄ and Alk inventories
#                2 B_CaCO₃ = Alk_river + R_AlkP PO₄_river
#                (river DOP adds no Alk + R_AlkP PO₄: its remineralisation takes back the Alk its uptake gives)
#
# The organic burial is set by `particulate_burial_coefficient` (b in the Dunne et al. fraction a + b g, with
# g = F_C² / (h + F_C)²) and the CaCO₃ burial by `saturated_calcite_burial_fraction`. Both are solved for at the end
# of every `adjustment_interval` from rolling means over the last `averaging_window` (the forcing cycle). The window
# spans many parameter values, so it holds floor fluxes which do not depend on them, not the burial:
#   - the organic burial is a ΣF_uncapped + b Σ(g F)_uncapped + cap ΣF_capped, where only which columns are capped
#     at `maximum_organic_burial_fraction` depends on b, so b is solved for from the means of the three sums
#   - the CaCO₃ burial is f × the rain onto saturated floors, so f is the target over its mean
#   - R_AlkP is the floor POP flux weighted mean
# where the organic floor flux F is that of the POP and the hard POP carried by the calcium carbonate.
#
# With `tuned_parameter = :half_saturation` the organic burial is balanced with h in place of b (b stays as set):
# for a model whose floors have less rain than those the fraction was fitted to (no shallow shelves), where b alone
# has to rise far above Dunne et al.'s 0.53. The burial is not linear in h, so the window holds instead, for each bin,
# the burial there was with the h in force and its sensitivity E = ∂B/∂ln h, as B − E ln(h / h₀) and E (h₀ = 1 mmol C
# m⁻² d⁻¹): the burial of each bin extrapolated in ln h. The h for the window's mean burial to be the rivers' input is
# then h₀ exp((P_river − mean(B − E ln(h / h₀))) / mean E), exact where the bins' h were the same and first order in
# their differences otherwise; h changes by at most a factor 2 at an adjustment.
#
# With a `neritic_sink` (`src/neritic_sink.jl`) the CaCO₃ which the deep-sea burial cannot bury is taken out at the
# surface instead: each adjustment sets the sink to N = max(0, target − f × the rain onto saturated floors), with f the
# fraction just solved for, so N is zero while burying a part of that rain is enough and f stays 1 while it is not. The
# target is unchanged, the rivers' gross alkalinity: the sink is counted with the burial. N is kept under half the
# rivers' alkalinity, so that no river cell loses more alkalinity to it than its river brings.

mutable struct SedimentBurialTuning{S, I, N}
                        sediment :: S
                 floor_integrals :: I       # global floor fluxes, mmol s⁻¹
                 phosphate_input :: Float64 # mmol P s⁻¹
        organic_phosphorus_input :: Float64 # mmol P s⁻¹
                alkalinity_input :: Float64 # mmol s⁻¹
                    bin_interval :: Float64 # s
                    accumulating :: Vector{Float64} # the floor fluxes time integrated over the current bin (mmol)
                          binned :: Matrix{Float64} # ... over each bin of the window (one column per bin)
                   bin_durations :: Vector{Float64} # s
                        next_bin :: Int
                     filled_bins :: Int
                  bin_start_time :: Float64 # s
                last_sample_time :: Float64 # s
                 tuned_parameter :: Symbol  # of the organic burial: :coefficient (b) or :half_saturation (h)
                    neritic_sink :: N       # a `NeriticCalciteSink` to hold the CaCO₃ the sediment cannot bury, or nothing
end

# h₀: the half saturation the burial is extrapolated from in ln h, 1 mmol C m⁻² d⁻¹ in the sediment's mmol C m⁻² s⁻¹
const reference_half_saturation = 1 / 86400

"""
    SedimentBurialTuning(simulation; river_input, averaging_window, adjustment_interval = 365days, tuned_parameter = :coefficient,
                         neritic_sink = nothing)

A callback which tunes the `particulate_burial_coefficient` (or, with `tuned_parameter = :half_saturation`, the
`particulate_burial_half_saturation`, leaving the coefficient as set) and `saturated_calcite_burial_fraction` of the
`BurialSediment` of `simulation`'s ocean so that the organic phosphorus burial balances the river phosphorus
input and the calcium carbonate burial (in the first carbonate replicate) balances the river alkalinity input,
with the steady state alkalinity budget of organic matter (see the notes at the top of `src/sediment_tuning.jl`).

`river_input` is the climatological global river input rate of `PO₄`, `DOP` and `Alk`, as a `NamedTuple`
in mmol s⁻¹ (e.g. `(PO₄ = ..., DOP = ..., Alk = ...)`).

The floor fluxes are accumulated whenever the callback is called, each call adding the global floor flux at that
instant weighted by the time since the previous call, as a time averaged output does. Add it on every iteration,

    add_callback!(simulation, tuning, IterationInterval(1); name = :sediment_burial_tuning)

so that it integrates the fluxes the sediment's tendencies see. The floor fluxes follow the light of the instant, so
a coarser schedule aliases with the day: every 10th of 16 steps a day sees only the 8 even steps, which in the
50-year confirmation run overestimated the calcium carbonate reaching saturated floors by 3.6 % in every year, left
the burial that far below its target and the alkalinity inventory rising by 1.4 Tmol yr⁻¹. The
parameters are solved for every `adjustment_interval` from the rolling mean over the last `averaging_window`,
which should be the forcing cycle (e.g. 21915 days for JRA55 1958--2017) so the interannual variability averages
out; until the window has filled, the mean is over what there is. The window is split into a whole number of bins
of about `adjustment_interval`, so they tile it exactly. The parameters and the binned fluxes are saved in
checkpoints, but once the callback is removed the tuned values must be passed to `BurialSediment` by hand. Of the
organic burial's parameters only the tuned one is taken from a checkpoint: the other is as the sediment was built.
A checkpoint written while the other parameter was tuned gives the calcium carbonate's fraction only, and the window
starts again from the pickup.

With `neritic_sink`, a [`NeriticCalciteSink`](@ref) whose fluxes are among the DIC's and alkalinity's surface fluxes,
its rate is set at each adjustment to the calcium carbonate burial's target less what the sediment buries, so that
the two together balance the rivers. Its rate is saved in checkpoints; a checkpoint with a rate cannot be picked up
without a sink.
"""
function SedimentBurialTuning(simulation; river_input, averaging_window, adjustment_interval = 365days, tuned_parameter = :coefficient,
                              neritic_sink = nothing)
    tuned_parameter in (:coefficient, :half_saturation) || throw(ArgumentError("tuned_parameter is :coefficient or :half_saturation, not $tuned_parameter"))

    ocean = simulation.model.ocean.model
    bgc = ocean.biogeochemistry
    s = bgc.sediment
    underlying = bgc.underlying_biogeochemistry
    grid = ocean.grid
    tracers = ocean.tracers
    fields = tracers[(:T, :S, :PO₄)]
    POP_floor_flux = sinking_floor_flux(underlying.detritus.sinking, ocean, s)
    CaCO₃_floor_flux = calcium_carbonate_floor_flux(underlying.inorganic_carbon)

    control = first(carbonate_replicates(underlying.inorganic_carbon))
    DIC, Alk = tracers[control.DIC], tracers[control.Alk]

    uncapped_POP = KernelFunctionOperation{Center, Center, Nothing}(uncapped_floor_flux_diagnostic, grid,
                                                                    s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux)

    uncapped_flux_dependence = KernelFunctionOperation{Center, Center, Nothing}(uncapped_flux_dependence_diagnostic, grid,
                                                                                s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux)

    capped_POP = KernelFunctionOperation{Center, Center, Nothing}(capped_floor_flux_diagnostic, grid,
                                                                  s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux)

    alkalinity_weighted_POP = KernelFunctionOperation{Center, Center, Nothing}(alkalinity_weighted_floor_flux_diagnostic, grid,
                                                                               s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux)

    saturated_CaCO₃ = KernelFunctionOperation{Center, Center, Nothing}(saturated_calcite_rain_diagnostic, grid,
                                                                       s, DIC, Alk, fields, CaCO₃_floor_flux)

    floor_integrals = if tuned_parameter == :coefficient
        (uncapped_POP = Field(Integral(uncapped_POP)),
         uncapped_flux_dependence = Field(Integral(uncapped_flux_dependence)),
         capped_POP = Field(Integral(capped_POP)),
         alkalinity_weighted_POP = Field(Integral(alkalinity_weighted_POP)),
         saturated_CaCO₃ = Field(Integral(saturated_CaCO₃)))
    else
        extrapolated_burial = KernelFunctionOperation{Center, Center, Nothing}(extrapolated_burial_diagnostic, grid,
                                                                               s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux)

        burial_sensitivity = KernelFunctionOperation{Center, Center, Nothing}(burial_sensitivity_diagnostic, grid,
                                                                              s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux)

        organic_rain = KernelFunctionOperation{Center, Center, Nothing}(organic_floor_flux_diagnostic, grid,
                                                                        s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux)

        (extrapolated_burial = Field(Integral(extrapolated_burial)),
         burial_sensitivity = Field(Integral(burial_sensitivity)),
         organic_rain = Field(Integral(organic_rain)),
         alkalinity_weighted_POP = Field(Integral(alkalinity_weighted_POP)),
         saturated_CaCO₃ = Field(Integral(saturated_CaCO₃)))
    end

    bins = max(1, round(Int, averaging_window / adjustment_interval))
    quantities = length(floor_integrals)

    # the first bin starts at the first call, so the callback can be added to a run picked up without it
    return SedimentBurialTuning(s, floor_integrals,
                                Float64(river_input.PO₄),
                                Float64(river_input.DOP),
                                Float64(river_input.Alk),
                                Float64(averaging_window / bins),
                                zeros(quantities),
                                zeros(quantities, bins),
                                zeros(bins),
                                1, 0, NaN, NaN, tuned_parameter, neritic_sink)
end

Base.summary(::SedimentBurialTuning) = "SedimentBurialTuning"
Base.show(io::IO, t::SedimentBurialTuning) = print(io, summary(t))

#####
##### Kernel functions (mmol m⁻² s⁻¹)
#####

# g in the Dunne et al. organic burial fraction a + b g of the POC floor flux F_C
@inline function burial_flux_dependence(s, F_C)
    h = s.particulate_burial_half_saturation[]
    return F_C^2 / (h + F_C)^2
end

@inline burial_fraction_capped(s, g) =
    s.particulate_burial_intercept[] + s.particulate_burial_coefficient[] * g ≥ s.maximum_organic_burial_fraction[]

@inline function uncapped_floor_flux_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    F = organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)

    g = burial_flux_dependence(s, carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields) * F)

    return ifelse(burial_fraction_capped(s, g), zero(F), F)
end

@inline function uncapped_flux_dependence_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    F = organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)

    g = burial_flux_dependence(s, carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields) * F)

    return ifelse(burial_fraction_capped(s, g), zero(F), g * F)
end

@inline function capped_floor_flux_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    F = organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)

    g = burial_flux_dependence(s, carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields) * F)

    return ifelse(burial_fraction_capped(s, g), F, zero(F))
end

# ∂B/∂ln h of the organic burial B = min(cap, a + b g) F: b F ∂g/∂ln h where the fraction is not capped, with
# ∂g/∂ln h = −2 h F_C² / (h + F_C)³
@inline function burial_sensitivity_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    F = organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    F_C = carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields) * F

    h = s.particulate_burial_half_saturation[]
    g = burial_flux_dependence(s, F_C)
    E = -2 * s.particulate_burial_coefficient[] * h * F_C^2 / (h + F_C)^3 * F

    return ifelse(burial_fraction_capped(s, g), zero(F), E)
end

# the organic burial extrapolated in ln h to the reference half saturation, B − E ln(h / h₀)
@inline function extrapolated_burial_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    F = organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)

    B = buried_POP_flux(s, F, carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields))
    E = burial_sensitivity_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)

    return B - E * log(s.particulate_burial_half_saturation[] / convert(typeof(F), reference_half_saturation))
end

@inline function alkalinity_weighted_floor_flux_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    F = organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)

    R_AlkP = nitrogen_ratio(i, j, kf, grid, bgc.plankton, bgc, fields) + 1

    return R_AlkP * F
end

# the calcium carbonate reaching floors where it would be buried, whatever the fraction buried there
@inline function saturated_calcite_rain_diagnostic(i, j, k, grid, s, DIC, Alk, fields, CaCO₃_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    F_CaCO₃ = summed_floor_flux(i, j, CaCO₃_floor_flux)

    Ω = floor_calcite_saturation(i, j, kf, grid, s.carbon_chemistry, DIC, Alk, fields)

    return ifelse(Ω > s.calcite_saturation_threshold[], F_CaCO₃, zero(F_CaCO₃))
end

#####
##### Sampling and adjustment
#####

function (tuning::SedimentBurialTuning)(simulation)
    time = simulation.model.ocean.model.clock.time

    if isnan(tuning.last_sample_time)
        tuning.bin_start_time = time
        tuning.last_sample_time = time
        return nothing
    end

    Δt = time - tuning.last_sample_time
    integrals = tuning.floor_integrals

    compute!(integrals)

    for (n, integral) in enumerate(integrals)
        tuning.accumulating[n] += Δt * only(Array(interior(integral)))
    end

    tuning.last_sample_time = time

    time - tuning.bin_start_time ≥ tuning.bin_interval && complete_bin!(tuning, time)

    return nothing
end

function complete_bin!(tuning, time)
    n = tuning.next_bin
    bins = length(tuning.bin_durations)

    tuning.binned[:, n] .= tuning.accumulating
    tuning.bin_durations[n] = time - tuning.bin_start_time

    tuning.accumulating .= 0
    tuning.bin_start_time = time
    tuning.next_bin = mod1(n + 1, bins)
    tuning.filled_bins = min(tuning.filled_bins + 1, bins)

    adjust_burial!(tuning)

    return nothing
end

function adjust_burial!(tuning)
    s = tuning.sediment
    filled = 1:tuning.filled_bins

    duration = sum(view(tuning.bin_durations, filled))
    means = NamedTuple{keys(tuning.floor_integrals)}(Tuple(sum(view(tuning.binned, :, filled), dims = 2) ./ duration))

    a = s.particulate_burial_intercept[]
    cap = s.maximum_organic_burial_fraction[]
    previous_coefficient = s.particulate_burial_coefficient[]
    previous_half_saturation = s.particulate_burial_half_saturation[]
    previous_fraction = s.saturated_calcite_burial_fraction[]

    P_input = tuning.phosphate_input + tuning.organic_phosphorus_input
    half_saturation_per_day = 86400 # the half saturations logged in mmol C m⁻² d⁻¹

    if tuning.tuned_parameter == :coefficient
        B_P = a * means.uncapped_POP + previous_coefficient * means.uncapped_flux_dependence + cap * means.capped_POP
        organic_rain = means.uncapped_POP + means.capped_POP

        coefficient = (P_input - a * means.uncapped_POP - cap * means.capped_POP) / means.uncapped_flux_dependence
        means.uncapped_flux_dependence > 0 && (s.particulate_burial_coefficient[] = max(coefficient, 0))

        means.uncapped_flux_dependence > 0 ||
            @warn "The organic burial fraction is capped everywhere, so the particulate_burial_coefficient cannot change it; raise maximum_organic_burial_fraction"

        coefficient < 0 &&
            @warn "The intercept alone buries more than the river P input (it needs a coefficient of $coefficient); lower particulate_burial_intercept"
    else
        # the window's burial at the half saturation now in force, and the half saturation for the rivers' input
        B_P = means.extrapolated_burial + means.burial_sensitivity * log(previous_half_saturation / reference_half_saturation)
        organic_rain = means.organic_rain

        if means.burial_sensitivity < 0
            wanted = reference_half_saturation * exp((P_input - means.extrapolated_burial) / means.burial_sensitivity)
            s.particulate_burial_half_saturation[] = clamp(wanted, previous_half_saturation / 2, 2 * previous_half_saturation)

            previous_half_saturation / 2 ≤ wanted ≤ 2 * previous_half_saturation ||
                @warn "The rivers' input wants a half saturation of $(wanted * half_saturation_per_day) mmol C m⁻² d⁻¹, more than a factor 2 from the last: changed by that factor only"
        else
            @warn "The organic burial does not depend on the half saturation (capped everywhere, or no coefficient), so it is left as it is"
        end
    end

    B_CaCO₃ = previous_fraction * means.saturated_CaCO₃

    # the floor flux weighted Alk:P of the organic matter (N:P + 1)
    R_AlkP = means.alkalinity_weighted_POP / organic_rain
    CaCO₃_target = (tuning.alkalinity_input + R_AlkP * tuning.phosphate_input) / 2

    fraction = CaCO₃_target / means.saturated_CaCO₃
    s.saturated_calcite_burial_fraction[] = clamp(fraction, 0, 1)

    Tmol_per_year = 365days / 1e15 # from mmol s⁻¹

    # what the sediment cannot bury of the target, with the fraction just set, leaves by the neritic sink
    sink = tuning.neritic_sink
    sink_report = ""

    if !isnothing(sink)
        previous_sink = sink.rate[]
        deep_burial = s.saturated_calcite_burial_fraction[] * means.saturated_CaCO₃
        wanted = max(CaCO₃_target - deep_burial, 0)
        ceiling = tuning.alkalinity_input / 2

        set_neritic_sink!(sink, min(wanted, ceiling))

        wanted > ceiling &&
            @warn "The neritic sink wanted, $(wanted * Tmol_per_year) Tmol CaCO₃ yr⁻¹, would take more alkalinity than the rivers bring: held at $(ceiling * Tmol_per_year)"

        sink_report = string("\n    neritic CaCO₃ sink ", previous_sink * Tmol_per_year, " → ", sink.rate[] * Tmol_per_year,
                             " Tmol yr⁻¹ (with the deep-sea burial ", deep_burial * Tmol_per_year, ": ",
                             (deep_burial + sink.rate[]) * Tmol_per_year, " of the target; ",
                             round(100 * sink.rate[] / (deep_burial + sink.rate[]), digits = 1), " % of the two, and 2 × it ",
                             round(200 * sink.rate[] / tuning.alkalinity_input, digits = 1), " % of the river Alk)")
    end

    @info string("Sediment burial with the current parameters, from the floor fluxes over the last ", prettytime(duration), ":\n",
                 "    organic P burial ", B_P * Tmol_per_year, " Tmol P yr⁻¹ (river P ", P_input * Tmol_per_year, ")\n",
                 "    CaCO₃ burial ", B_CaCO₃ * Tmol_per_year, " Tmol yr⁻¹ (target ",
                 CaCO₃_target * Tmol_per_year, ", river Alk ", tuning.alkalinity_input * Tmol_per_year, " Tmol yr⁻¹)\n",
                 "    particulate_burial_coefficient ", previous_coefficient, " → ", s.particulate_burial_coefficient[], "\n",
                 "    particulate_burial_half_saturation ", previous_half_saturation * half_saturation_per_day, " → ",
                 s.particulate_burial_half_saturation[] * half_saturation_per_day, " mmol C m⁻² d⁻¹\n",
                 "    saturated_calcite_burial_fraction ", previous_fraction, " → ", s.saturated_calcite_burial_fraction[],
                 sink_report)

    fraction > 1 && isnothing(sink) &&
        @warn "Burying all the calcium carbonate reaching saturated floors falls short of the alkalinity target (it needs a fraction of $fraction)"

    return nothing
end

#####
##### Checkpointing, through the callback's entry in the simulation checkpoint
#####

function Oceananigans.prognostic_state(tuning::SedimentBurialTuning)
    s = tuning.sediment

    state = (; particulate_burial_coefficient = s.particulate_burial_coefficient[],
               particulate_burial_half_saturation = s.particulate_burial_half_saturation[],
               saturated_calcite_burial_fraction = s.saturated_calcite_burial_fraction[],
               tuned_parameter = string(tuning.tuned_parameter),
               accumulating = tuning.accumulating,
               binned = tuning.binned,
               bin_durations = tuning.bin_durations,
               next_bin = tuning.next_bin,
               filled_bins = tuning.filled_bins,
               bin_start_time = tuning.bin_start_time,
               last_sample_time = tuning.last_sample_time)

    # only with a sink, so that a run without one writes the checkpoints it always has
    return isnothing(tuning.neritic_sink) ? state : merge(state, (; neritic_calcite_sink = tuning.neritic_sink.rate[]))
end

function Oceananigans.restore_prognostic_state!(tuning::SedimentBurialTuning, from)
    s = tuning.sediment

    s.saturated_calcite_burial_fraction[] = from.saturated_calcite_burial_fraction

    # the neritic sink's rate, before anything which may return: a checkpoint without one (written before the sink, or
    # by a run without it) leaves the rate the sink was built with
    if hasproperty(from, :neritic_calcite_sink)
        if isnothing(tuning.neritic_sink)
            from.neritic_calcite_sink == 0 ||
                error("The checkpoint has a neritic CaCO₃ sink of $(from.neritic_calcite_sink) mmol s⁻¹ and this run has none: give the run its sink (NERITIC_SINK=on)")
        else
            set_neritic_sink!(tuning.neritic_sink, from.neritic_calcite_sink)
        end
    end

    # checkpoints from before the half saturation could be tuned have no `tuned_parameter`: the coefficient was
    saved_parameter = hasproperty(from, :tuned_parameter) ? Symbol(from.tuned_parameter) : :coefficient

    if saved_parameter != tuning.tuned_parameter
        @info "The checkpoint's burial tuning adjusted the $saved_parameter and this run's adjusts the $(tuning.tuned_parameter): " *
              "the organic burial's parameters are as the sediment was built and the window of floor fluxes starts again"
        return tuning
    end

    # only the tuned parameter: the other is a setting of the run
    if tuning.tuned_parameter == :coefficient
        s.particulate_burial_coefficient[] = from.particulate_burial_coefficient
    else
        s.particulate_burial_half_saturation[] = from.particulate_burial_half_saturation
    end

    copyto!(tuning.accumulating, from.accumulating)
    copyto!(tuning.binned, from.binned)
    copyto!(tuning.bin_durations, from.bin_durations)
    tuning.next_bin = from.next_bin
    tuning.filled_bins = from.filled_bins
    tuning.bin_start_time = from.bin_start_time
    tuning.last_sample_time = from.last_sample_time

    return tuning
end

Oceananigans.restore_prognostic_state!(::SedimentBurialTuning, ::Nothing) = nothing
