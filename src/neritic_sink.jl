using Oceananigans: Oceananigans, Field, Center, Integral, interior
using Oceananigans.BoundaryConditions: FluxBoundaryCondition
using Oceananigans.Fields: compute!

# An unresolved neritic CaCO₃ burial, as a surface flux of DIC and alkalinity out of the ocean where the rivers enter.
#
# The rivers' alkalinity is balanced in steady state by CaCO₃ burial, (Alk_river + R_AlkP PO₄_river) / 2 (see
# `src/sediment_tuning.jl`). The model's sediment buries only the CaCO₃ sinking to deep-sea floors: with all of what
# reaches saturated floors buried it is about 14.5 Tmol yr⁻¹ where the rivers need 19.2, and all that reaches any floor
# is 19.5, so the saturation threshold could only close the budget by ending the dissolution at the floor. In the real
# ocean half or more of the CaCO₃ accumulates on shelves, banks and reefs (Milliman 1993; Milliman and Droxler 1995),
# which the model has none of. The shortfall is taken to be that burial: N mmol CaCO₃ s⁻¹ leaves as 2 N of alkalinity
# and N of DIC, spread over the surface as the rivers' alkalinity is, so every river cell keeps a net input of
# alkalinity (the fraction 1 − 2 N / Alk_river of its river's).
#
# The fluxes are plain fields (mmol m⁻² s⁻¹, positive out of the ocean, as a top flux boundary condition is), rewritten
# whenever the rate is set, so the step after sees the new rate with nothing recompiled. The rivers' own fluxes are
# not touched: they stay what the rivers bring, in the tuning's target and in the saved river file.

# the rate the OAEMIP historical runs' spin-up ended with: 7.467 Tmol CaCO₃ yr⁻¹ (of 365 days), in mmol s⁻¹
const DEFAULT_NERITIC_SINK_RATE = 7.467e15 / (365 * 86400)

struct NeriticCalciteSink{F}
            pattern :: F                       # m⁻²: the share of the sink in each column ÷ its area; integrates to 1
        carbon_flux :: F                       # mmol C m⁻² s⁻¹
    alkalinity_flux :: F                       # mmol m⁻² s⁻¹
               rate :: Base.RefValue{Float64}  # mmol CaCO₃ s⁻¹
end

"""
    NeriticCalciteSink(grid, river_alkalinity_flux; rate = DEFAULT_NERITIC_SINK_RATE)

A CaCO₃ sink of `rate` (mmol CaCO₃ s⁻¹; default 7.467 Tmol yr⁻¹, the rate the OAEMIP historical runs' spin-up was
tuned to) at the surface with the pattern of `river_alkalinity_flux`, the rivers'
alkalinity flux field (mmol m⁻² s⁻¹, negative into the ocean). Give its fluxes to the tracers with
[`neritic_sink_fluxes`](@ref) and change the rate with [`set_neritic_sink!`](@ref); `SedimentBurialTuning` does when
given the sink.
"""
function NeriticCalciteSink(grid, river_alkalinity_flux; rate = DEFAULT_NERITIC_SINK_RATE)
    total = Field(Integral(river_alkalinity_flux))
    compute!(total)
    total = only(Array(interior(total))) # mmol s⁻¹, negative

    total < 0 || throw(ArgumentError("the rivers bring no alkalinity ($total mmol s⁻¹) to give the neritic sink its pattern"))

    pattern, carbon_flux, alkalinity_flux = ntuple(_ -> Field{Center, Center, Nothing}(grid), 3)
    interior(pattern) .= interior(river_alkalinity_flux) ./ total

    sink = NeriticCalciteSink(pattern, carbon_flux, alkalinity_flux, Ref(0.0))
    set_neritic_sink!(sink, rate)

    return sink
end

"set the sink's rate (mmol CaCO₃ s⁻¹) and its fluxes: `rate` of DIC and twice it of alkalinity"
function set_neritic_sink!(sink::NeriticCalciteSink, rate)
    sink.rate[] = rate
    interior(sink.carbon_flux) .= rate .* interior(sink.pattern)
    interior(sink.alkalinity_flux) .= 2 .* interior(sink.carbon_flux)
    return sink
end

"""
    neritic_sink_fluxes(sink, tracer_names)

The sink's surface fluxes for those of `tracer_names` which are a DIC or an alkalinity (of any carbonate replicate,
each of which is given the same flux, as with the rivers), as a `NamedTuple` of `FluxBoundaryCondition`s to add to
those tracers' other surface fluxes.
"""
function neritic_sink_fluxes(sink::NeriticCalciteSink, tracer_names)
    flux(name) = Carbonanigans.replicated_tracer(name) == :Alk ? sink.alkalinity_flux : sink.carbon_flux
    names = Tuple(name for name in tracer_names if Carbonanigans.replicated_tracer(name) in (:DIC, :Alk))

    return NamedTuple{names}(map(name -> FluxBoundaryCondition(flux(name)), names))
end
