using Oceananigans: Oceananigans, Integral
using Oceananigans.Architectures: architecture
using Oceananigans.Fields: Field, interior, compute!, set!
using Oceananigans.Grids: Center
using Oceananigans.Utils: launch!
using KernelAbstractions: @kernel, @index

#####
##### Holding the total water of the ocean, sea ice and snow at its initial value
##### (from OMIPSimulations' src/omip_simulation.jl, NumericalEarth jsw/omip-bgc at 475239af6)
#####
#
# A forced configuration cannot close its surface water budget: precipitation and runoff are prescribed
# while evaporation is computed from the model state, so the ocean drifts in volume. `NormalizeTotalWater`
# holds the total ocean + sea-ice + snow water to its initial value by lowering the free surface, removing
# the water from the whole column. Every tracer is rescaled by the same factor, so the water removed is pure
# freshwater and no tracer content (heat, salt or biogeochemical) goes with it.
#
# NumericalEarth's `TotalWaterNormalization` is the same callback but rescales only T and S, which removes the
# biogeochemical tracers with the water at their column-mean concentration, so this one is kept here until
# that rescales every tracer.

"""
    struct NormalizeTotalWater{S, O, I, N, A, FT}

Removes the drift in total ocean + sea-ice + snow water by adjusting the free surface, rescaling
tracer concentrations by the same factor so their content is unchanged. The reductions that measure
the total are materialized once here and recomputed in place, so stepping allocates nothing. The
reference, total and correction stay 1×1×1 arrays that are only ever combined by broadcasting:
reading one as a scalar would index a GPU array from the host.
"""
struct NormalizeTotalWater{S, O, I, N, A, FT}
    surface_height  :: S     # workspace holding `η` on the ocean grid (see `compute_total_water!`)
    ocean_water     :: O     # ∫η dA
    sea_ice_water   :: I     # ∫hⁱ ℵ dA, or `nothing` without sea ice
    snow_water      :: N     # ∫hˢ ℵ dA, or `nothing` without snow
    reference_water :: A     # total water to hold to, in freshwater-equivalent volume
    total_water     :: A     # workspace for the current total
    correction      :: A     # workspace for δ, the sea-level adjustment
    density_ratios  :: NTuple{2, FT}   # ρⁱ/ρᵒ and ρˢ/ρᵒ
    wet_area        :: FT    # ∫dA over wet columns, the area the correction is spread over
    relaxation      :: FT    # fraction of the excess removed each step
end

function NormalizeTotalWater(coupled_model, Δt, averaging_timescale)
    grid = coupled_model.ocean.model.grid
    FT = eltype(grid)

    unit_area = Field{Center, Center, Nothing}(grid)
    set!(unit_area, 1)
    wet_area = Array(interior(compute!(Field(Integral(unit_area)))))[1]

    surface_height = Field{Center, Center, Nothing}(grid)
    ocean_water = Field(Integral(surface_height))

    sea_ice = coupled_model.sea_ice
    ρᵒ = coupled_model.interfaces.ocean_properties.reference_density

    sea_ice_water, snow_water, density_ratios = if isnothing(sea_ice)
        nothing, nothing, (zero(FT), zero(FT))
    else
        si = sea_ice.model
        hˢ = si.snow_thickness
        (Field(Integral(si.ice_thickness * si.ice_concentration)),
         isnothing(hˢ) ? nothing : Field(Integral(hˢ * si.ice_concentration)),
         (convert(FT, uniform_value(si.sea_ice_density) / ρᵒ),
          convert(FT, uniform_value(si.snow_density) / ρᵒ)))
    end

    reference_water, total_water, correction = (similar(interior(ocean_water)) for _ in 1:3)
    relaxation = isnothing(averaging_timescale) ? one(FT) : convert(FT, Δt / averaging_timescale)

    normalization = NormalizeTotalWater(surface_height, ocean_water, sea_ice_water, snow_water,
                                        reference_water, total_water, correction, density_ratios,
                                        convert(FT, wet_area), relaxation)

    compute_total_water!(normalization, coupled_model)
    reference_water .= total_water

    return normalization
end

# Remove the volume drift by adjusting the free surface. Avoids problems with spurious convection
# appearing where it should not when using a surface restoring. Every tracer's concentration is scaled
# by H / (H - d) so its column content is unchanged: rescaling only T and S removed the biogeochemical
# tracers with the water, at their column-mean concentration.
#
# One statement for each tracer, written out when the method is generated. A recursion over `Base.tail` is not
# inferred for a tuple of more than 32 (its splat is given up on), and the GPU compiler then refuses the kernel
# (`unsupported dynamic function invocation (call to argtail)`): 12 carbonate system replicates have 36 tracers.
@generated function rescale_tracers!(tracers::Tuple, i, j, k, f)
    statements = [:(@inbounds tracers[$n][i, j, k] *= f) for n in 1:fieldcount(tracers)]

    return quote
        Base.@_inline_meta
        $(statements...)
        return nothing
    end
end

@kernel function _correct_sea_level!(η, tracers, grid, δ, k_top)
    i, j = @index(Global, NTuple)
    h = Oceananigans.Grids.static_column_depthᶜᶜᵃ(i, j, grid)
    @inbounds ηⁿ = η[i, j, k_top]
    H = h + ηⁿ
    @inbounds d = δ[1, 1, 1]
    correctable = (h > 0) & (H - d > 0)
    f = ifelse(correctable, H / (H - d), one(grid))

    for k in 1:size(grid, 3)
        rescale_tracers!(tracers, i, j, k, f)
    end

    @inbounds η[i, j, k_top] = ηⁿ - ifelse(correctable, d, zero(grid))
end

function correct_sea_level!(ocean_model, δ)
    grid = ocean_model.grid
    Nx, Ny, Nz = size(grid)
    η = ocean_model.free_surface.displacement

    launch!(architecture(grid), grid, Oceananigans.Utils.KernelParameters(1:Nx, 1:Ny), _correct_sea_level!,
            η, values(ocean_model.tracers), grid, δ, Nz + 1)

    # Refresh `σⁿ` from the corrected `η`.
    Oceananigans.Models.HydrostaticFreeSurfaceModels.update_zstar_scaling!(grid, η)

    return nothing
end

@inline uniform_value(ρ) = ρ
@inline uniform_value(ρ::Oceananigans.Fields.ConstantField) = ρ.constant

"""
    compute_total_water!(n::NormalizeTotalWater, coupled_model)

Accumulate into `n.total_water` the water held by the ocean, sea ice and snow in freshwater-equivalent
volume, up to the fixed reference volume `V₀` that cancels when differences are taken. `∫η dA` is a
reduction over wet columns rather than over every cell, which keeps the summation roundoff orders of
magnitude below the drift being removed. Recomputes `n`'s reductions in place and allocates nothing.
"""
function compute_total_water!(n::NormalizeTotalWater, coupled_model)
    # `Integral` over the free surface's own grid over-counts: with a `SplitExplicitFreeSurface` the
    # displacement lives on a grid with extended halos, and reducing there returns an area 1.5× the
    # wet area. Copying onto the ocean grid, where the same reduction gives ∫dA correctly, costs one
    # 2-D copy per step against three reductions of the same size.
    interior(n.surface_height) .= interior(coupled_model.ocean.model.free_surface.displacement)
    n.total_water .= interior(compute!(n.ocean_water))

    ρⁱ, ρˢ = n.density_ratios
    isnothing(n.sea_ice_water) || (n.total_water .+= ρⁱ .* interior(compute!(n.sea_ice_water)))
    isnothing(n.snow_water)    || (n.total_water .+= ρˢ .* interior(compute!(n.snow_water)))

    return n.total_water
end

# Checkpoint the reference state
Oceananigans.prognostic_state(n::NormalizeTotalWater) = (; reference_water = Array(n.reference_water)[1])

function Oceananigans.restore_prognostic_state!(n::NormalizeTotalWater, state)
    n.reference_water .= state.reference_water
    return n
end

function (n::NormalizeTotalWater)(sim)
    compute_total_water!(n, sim.model)
    n.correction .= n.relaxation .* (n.total_water .- n.reference_water) ./ n.wet_area
    correct_sea_level!(sim.model.ocean.model, n.correction)
    return nothing
end
