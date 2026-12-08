using Oceananigans: Field, Forcing, set!
using Oceananigans.Grids: Center
using Oceananigans.Operators: Δzᶜᶜᶜ
using JLD2: jldopen

#####
##### A prescribed sedimentary iron source (MARBL's `fesedflux`, after Moore & Braucher 2008), from the file written by
##### scripts/build_sediment_iron.jl: mmol Fe m⁻² s⁻¹ per model column area, positive into the ocean, a value for each
##### level (`iron_source`) or for the floor cell only (`iron_source_floor`).
#####
##### Placement "levels" adds it as a forcing of `Fe`, flux / Δz in each level (beside the dust forcing: pass a
##### tuple), so the source sits at the depth of the shelf even where the model floor is deeper. Placement "floor"
##### applies the column's total as an immersed-boundary flux through the floor face of the floor cell, which
##### Oceananigans evaluates for the cells next to an immersed face (a zero flux boundary condition is skipped).
#####

@inline sediment_iron_tendency(i, j, k, grid, clock, fields, flux) = @inbounds flux[i, j, k] / Δzᶜᶜᶜ(i, j, k, grid) # mmol m⁻³ s⁻¹

function sediment_iron_field(grid, file, name, scale)
    data = jldopen(file, "r") do f
        f["size"] == size(grid) || throw(ArgumentError("$file was built for a grid of size $(f["size"]), not $(size(grid))"))
        f[name]
    end

    field = ndims(data) == 3 ? Field{Center, Center, Center}(grid) : Field{Center, Center, Nothing}(grid)
    set!(field, scale .* reshape(data, size(data, 1), size(data, 2), :))

    return field
end

"""
    sediment_iron_forcing(grid, file; scale = 1)

A forcing for `Fe` (mmol Fe m⁻³ s⁻¹) of the per-level sedimentary iron source in `file` (see
scripts/build_sediment_iron.jl) times `scale`. The source is the gross benthic efflux of Elrod et al.'s benthic chamber
scaling (0.68 µmol Fe m⁻² d⁻¹ per mmol C m⁻² d⁻¹) or of Dale et al. (2015)'s γ tanh(C_ox / O₂) (the builder's
`SEDIMENT_IRON_FORMULA=dale`; notes/sediment_iron_dale_plan.md), much of which is oxidised and scavenged on the
shelf by resuspended and lithogenic particles that the model does not have; `scale` is the escape efficiency, the
fraction that escapes that loss (1 keeps the gross efflux; see notes/bgc_iron_sources_evaluation.md; the two
formulae differ in magnitude, so the same escaping supply needs a different `scale`). Combine with the dust
forcing as a tuple,
`Fe = (dust_deposition, sediment_iron_forcing(grid, file))`.
"""
sediment_iron_forcing(grid, file; scale = 1) =
    Forcing(sediment_iron_tendency; discrete_form = true, parameters = sediment_iron_field(grid, file, "iron_source", scale))
