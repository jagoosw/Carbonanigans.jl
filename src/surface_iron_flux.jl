using KernelAbstractions: @kernel, @index
using Oceananigans.Architectures: architecture, on_architecture, CPU
using Oceananigans.Fields: Field, Center
using Oceananigans.Operators: Δzᶜᶜᶜ
using Oceananigans.Units: Time
using Oceananigans.Utils: launch!
using Oceananigans.OutputReaders: interpolating_time_indices

import Oceananigans.OutputReaders: extract_field_time_series, update_field_time_series!

"""
    SurfaceIronFlux(series; scale = 1)

A forcing for `Fe` (mmol Fe m⁻³ s⁻¹) putting the surface iron deposition `series` (a 2D `FieldTimeSeries` on the
model grid, mmol Fe m⁻² s⁻¹, positive into the ocean, e.g. `CESMDeposition(grid, :iron_flux)`) times `scale` into
the top cell, as MARBL's `iron_flux` (marbl_surface_flux_mod.F90). Combine it with the dust dissolving through the
column (`InterpolatedIronDust`) as a tuple.

As NumericalOcean's `InterpolatedIronDust`, the series is interpolated in time once per update into a 2D field
(the model's refresh of its `FieldTimeSeries` in `update_state!`) rather than in every cell of the `Fe` tendency.
"""
struct SurfaceIronFlux{S, T, F, FT}
          series :: S  # host only
       cpu_times :: T  # host only
    surface_flux :: F  # mmol Fe m⁻² s⁻¹, positive into the ocean
           scale :: FT
end

function SurfaceIronFlux(series; scale = 1)
    surface_flux = Field{Center, Center, Nothing}(series.grid)
    cpu_times = on_architecture(CPU(), series.times)
    flux = SurfaceIronFlux(series, cpu_times, surface_flux, convert(eltype(series.grid), scale))
    update_surface_iron_flux!(flux, zero(eltype(cpu_times)))
    return flux
end

Adapt.adapt_structure(to, flux::SurfaceIronFlux) =
    SurfaceIronFlux(nothing, nothing, adapt(to, flux.surface_flux), flux.scale)

@inline (flux::SurfaceIronFlux)(i, j, k, grid, clock, model_fields) =
    @inbounds ifelse(k == grid.Nz, flux.surface_flux[i, j, 1] / Δzᶜᶜᶜ(i, j, k, grid), zero(grid))

Base.summary(::SurfaceIronFlux) = "SurfaceIronFlux"
Base.show(io::IO, flux::SurfaceIronFlux) = print(io, "SurfaceIronFlux into the top cell, times ", flux.scale)

@kernel function _interpolate_surface_iron_flux!(surface_flux, series, scale, ñ, n₁, n₂)
    i, j = @index(Global, NTuple)

    @inbounds begin
        ψ₁ = series[i, j, 1, n₁]
        ψ₂ = series[i, j, 1, n₂]
        surface_flux[i, j, 1] = scale * ifelse(n₁ == n₂, ψ₁, ψ₂ * ñ + ψ₁ * (1 - ñ))
    end
end

function update_surface_iron_flux!(flux::SurfaceIronFlux, time)
    series = flux.series
    grid = flux.surface_flux.grid

    ñ, n₁, n₂ = interpolating_time_indices(series.time_indexing, flux.cpu_times, time)

    launch!(architecture(grid), grid, :xy, _interpolate_surface_iron_flux!, flux.surface_flux, series, flux.scale, ñ, n₁, n₂)

    return nothing
end

extract_field_time_series(flux::SurfaceIronFlux) = (extract_field_time_series(flux.series)..., flux)

update_field_time_series!(flux::SurfaceIronFlux, time::Time) = update_surface_iron_flux!(flux, time.time)
