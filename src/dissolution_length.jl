using Oceananigans: Oceananigans
using Oceananigans.Grids: Center, Face, znode

#####
##### Dissolution length scales for implicitly sinking particles following MARBL's (src/marbl_settings_mod.F90 and
##### src/marbl_interior_tendency_mod.F90 of MARBL, development branch at 6b2a5e4):
#####
#####   soft POC: parm_POC_diss = 100 m (settings:406) × s(z)
#####   CaCO₃:    parm_CaCO3_diss = 500 m (settings:410) × s(z), except for the fraction parm_CaCO3_gamma = 0.02
#####             (settings:411) of the production which is hard and dissolves over 40 000 m (DECAY_Hard,
#####             interior:2740, 2797-2798)
#####   hard POC: carried by the CaCO₃ at parm_hPOC_CaCO3_ratio = 0.01 g C / g CaCO₃ (settings:412,
#####             interior:2877-2881), so it dissolves with the CaCO₃ (the `hard_organic_carbon_ratio` of
#####             `ImplicitCalciumCarbonate`)
#####
##### where s(z) is piecewise linear in the depth of the bottom of the cell through 1 at 100 m (and above), 3.6 at
##### 250 m, 4.7 at 500 m and 4.8 at 1000 m (and below) (parm_scalelen_z and parm_scalelen_vals, settings:419-420,
##### interior:2722-2736). The soft POC and CaCO₃ lengths (but not the hard 40 000 m) are lengthened where O₂ is
##### low, by a factor rising linearly from 1 at 45 mmol m⁻³ to 2.6 at 5 mmol m⁻³ and below (o2_sf_o2_range_hi,
##### o2_sf_o2_range_lo and o2_sf_val_lo_o2, settings:414-416, interior:2757-2774).
#####
##### MARBL integrates the flux exactly across each cell (F exp(-Δz / ℓ)), while `ImplicitSinking` takes
##### F / (1 + Δz / ℓ), which agrees to second order in Δz / ℓ.
#####

struct MARBLDissolutionLength{FT, N}
              base_length :: FT            # m
                   depths :: NTuple{N, FT} # m, positive down
            scale_factors :: NTuple{N, FT} # –
    high_oxygen_threshold :: FT            # mmol O₂ m⁻³
     low_oxygen_threshold :: FT            # mmol O₂ m⁻³
        low_oxygen_factor :: FT            # –
end

"""
    MARBLDissolutionLength(FT = Oceananigans.defaults.FloatType; kwargs...)

A dissolution length scale (m) for implicitly sinking particles (e.g. the `dissolution_lengths` of
`DissolvedParticulate` detritus or `ImplicitCalciumCarbonate`): `base_length` times a scale factor which is
piecewise linear in the depth of the bottom of the cell through `scale_factors` at `depths` (m, positive down,
increasing), lengthened where O₂ is low. The defaults are MARBL's soft particulate organic carbon; MARBL's soft
CaCO₃ is `base_length = 500`. See the notes at the top of `src/dissolution_length.jl`.

Keyword Arguments
=================
- `base_length`: the length (m) where the scale factor is 1 (default 100)
- `depths`, `scale_factors`: the knots of the scale factor (m and –); constant beyond the first and last
  (default 1, 3.6, 4.7 and 4.8 at 100, 250, 500 and 1000 m)
- `high_oxygen_threshold`: O₂ (mmol m⁻³) below which the length is lengthened (default 45)
- `low_oxygen_threshold`: O₂ (mmol m⁻³) below which it is lengthened by `low_oxygen_factor` (default 5)
- `low_oxygen_factor`: the most it is lengthened (default 2.6)
"""
function MARBLDissolutionLength(FT = Oceananigans.defaults.FloatType;
                                base_length = 100,
                                depths = (100, 250, 500, 1000),
                                scale_factors = (1, 3.6, 4.7, 4.8),
                                high_oxygen_threshold = 45,
                                low_oxygen_threshold = 5,
                                low_oxygen_factor = 2.6)

    length(depths) == length(scale_factors) ||
        throw(ArgumentError("there are $(length(depths)) depths but $(length(scale_factors)) scale_factors"))

    issorted(depths) || throw(ArgumentError("the depths must be increasing"))

    return MARBLDissolutionLength(convert(FT, base_length),
                                  convert.(FT, Tuple(depths)),
                                  convert.(FT, Tuple(scale_factors)),
                                  convert(FT, high_oxygen_threshold),
                                  convert(FT, low_oxygen_threshold),
                                  convert(FT, low_oxygen_factor))
end

# the sum of the clamped increments, so constant beyond the ends and without branches
@inline function piecewise_linear(x, xs, ys)
    y = first(ys)

    for n in 2:length(xs)
        y += clamp((x - xs[n-1]) / (xs[n] - xs[n-1]), zero(x), one(x)) * (ys[n] - ys[n-1])
    end

    return y
end

@inline function low_oxygen_factor(ℓ::MARBLDissolutionLength, O₂)
    f = (ℓ.high_oxygen_threshold - O₂) / (ℓ.high_oxygen_threshold - ℓ.low_oxygen_threshold)
    return 1 + (ℓ.low_oxygen_factor - 1) * clamp(f, zero(f), one(f))
end

# like MARBL, the scale factor is evaluated at the bottom of the cell
@inline function (ℓ::MARBLDissolutionLength)(i, j, k, grid, clock, fields)
    depth = - znode(i, j, k, grid, Center(), Center(), Face())
    O₂ = @inbounds fields.O₂[i, j, k]

    return ℓ.base_length * piecewise_linear(depth, ℓ.depths, ℓ.scale_factors) * low_oxygen_factor(ℓ, O₂)
end

Base.summary(::MARBLDissolutionLength{FT}) where FT = "MARBLDissolutionLength{$FT}"
Base.show(io::IO, ℓ::MARBLDissolutionLength) = print(io, summary(ℓ))
