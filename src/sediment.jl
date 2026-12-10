using Oceananigans: Oceananigans
using Oceananigans.AbstractOperations: KernelFunctionOperation
using Oceananigans.Architectures: architecture
using Oceananigans.Grids: Center, Face, RectilinearGrid, znode, φnode
using Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid
using Oceananigans.Operators: Δrᶜᶜᶜ
using Oceananigans.Units: day
using Oceananigans.Utils: launch!
using KernelAbstractions: @kernel, @index
using SeawaterPolynomials.TEOS10: θᴾ_from_Θ

using OceanBioME: CarbonChemistry, ImplicitSinking, ExplicitSinking, ImplicitCalciumCarbonate, SimpleIron
using OceanBioME.Sediments: sinking_flux, vertical_advection_scheme, calculate_bottom_indices
using OceanBioME.Models.CarbonChemistryModel: calcium_carbonate_saturation
using OceanBioME.Models.NutrientsPlanktonDetritusModels: carbon_ratio, nitrogen_ratio, iron_ratio
using OceanBioME.Models.NutrientsPlanktonDetritusModels.InorganicCarbonModels: hard_organic_ratio
using OceanBioME.Models.NutrientsPlanktonDetritusModels.OxygenModels: oxygen_consumption_fraction

import Oceananigans.Biogeochemistry: update_tendencies!, update_biogeochemical_state!

#####
##### Burial at the sea floor, following MARBL (src/marbl_interior_tendency_mod.F90 of MARBL, development branch
##### at 6b2a5e4):
#####
#####   organic matter: the Dunne et al. fraction 0.013 + 0.53 F² / (7 + F)² of the POC floor flux F
#####                   (mmol C m⁻² d⁻¹), the soft and hard (CaCO₃-ballasted) POC (interior:3068), times
#####                   POC_bury_coeff and capped at POM_bury_frac_max = 0.8, is buried (interior:3074-3076);
#####                   the rest is remineralised in the floor cell
#####   CaCO₃:          all of the floor flux is buried where the floor cell's CO₃²⁻ exceeds
#####                   caco3_bury_thres_omega_calc = 0.89 × its calcite saturation, i.e. Ω_calcite > 0.89
#####                   (interior:3160-3171; settings:421-423, where the alternative is a fixed 3000 m depth), and
#####                   none of it elsewhere, where it dissolves in the floor cell (interior:3183-3186)
#####
##### Here the organic coefficient (`particulate_burial_coefficient`) and the fraction of the CaCO₃ reaching
##### floors with Ω_calcite > `calcite_saturation_threshold` which is buried (`saturated_calcite_burial_fraction`,
##### 1 in MARBL) are `Ref`s, so that `SedimentBurialTuning` can balance them against the rivers. The CaCO₃ floor
##### flux is that of `ImplicitCalciumCarbonate` (the sum of its classes), shared by the carbonate replicates,
##### each of which buries it according to its own floor Ω_calcite.
#####
##### Iron: the iron of the organic matter remineralised in the floor cell is released with it (at the plankton's
##### Fe:P, zero with an `IronQuota`). The rest of the iron reaching the floor, that of the buried organic matter and,
##### where `SimpleIron` carries its particulate iron (scavenged, and with an `IronQuota` the plankton's) down through
##### an open bottom, the particulate iron, would be buried; the fraction
##### `iron_return_fraction` of it (a `Ref`, 0 by default, when all of it is buried as MARBL buries its particulate
##### iron, interior:3210-3220) is instead released in the floor cell. MARBL's separate sedimentary iron source
##### (`fesedflux`) is not included.
#####

struct BurialSediment{P, CC, FI}
          particulate_burial_intercept :: P  # –
        particulate_burial_coefficient :: P  # –
    particulate_burial_half_saturation :: P  # mmol C m⁻² s⁻¹
       maximum_organic_burial_fraction :: P  # –
          calcite_saturation_threshold :: P  # Ω_calcite
     saturated_calcite_burial_fraction :: P  # –
                  iron_return_fraction :: P  # –
                      carbon_chemistry :: CC
                         floor_indices :: FI
end

"""
    BurialSediment(grid; kwargs...)

A sediment for the `sediment` slot of a `NutrientsPlanktonDetritus` biogeochemistry (e.g. `MITgcmDIC`) whose
`DissolvedParticulate` detritus sinks either implicitly out of an open bottom or explicitly, and whose
`ImplicitCalciumCarbonate` sinks out of an open bottom. The organic phosphorus reaching the floor, the POP and the
hard POP carried by the calcium carbonate, is instantly remineralised in the floor cell, less the organic matter
buried, and the calcium carbonate reaching the floor is buried where the
bottom water's Ω_calcite exceeds a threshold and dissolved in the floor cell elsewhere. See the notes at the top of
`src/sediment.jl`.

It needs nothing from the biogeochemistry, so it is built before it. The parameters are `Ref`s which can be
changed while running.

Keyword Arguments
=================
- `particulate_burial_intercept`, `particulate_burial_coefficient`, `particulate_burial_half_saturation`:
  the Dunne et al. organic burial fraction `a + b F² / (h + F)²` of the POC floor flux `F`; `h` in
  mmol C m⁻² s⁻¹ (default 7 mmol C m⁻² d⁻¹)
- `maximum_organic_burial_fraction`: the cap on the organic burial fraction (default 0.8)
- `calcite_saturation_threshold`: calcium carbonate is buried where the bottom water Ω_calcite exceeds this
  (default MARBL's 0.89)
- `saturated_calcite_burial_fraction`: the fraction of the calcium carbonate reaching saturated floors that is
  buried (default 1)
- `iron_return_fraction`: the fraction of the iron reaching the floor that is not released with the remineralised
  organic matter (the iron of the buried organic matter and the particulate iron) which is released in the floor cell
  rather than buried (default 0)
- `carbon_chemistry`: the `CarbonChemistry` the saturation is diagnosed with
"""
function BurialSediment(grid;
                        particulate_burial_intercept = 0.013,
                        particulate_burial_coefficient = 0.53,
                        particulate_burial_half_saturation = 7 / day,
                        maximum_organic_burial_fraction = 0.8,
                        calcite_saturation_threshold = 0.89,
                        saturated_calcite_burial_fraction = 1,
                        iron_return_fraction = 0,
                        carbon_chemistry = CarbonChemistry(eltype(grid)))

    FT = eltype(grid)

    return BurialSediment(Ref(convert(FT, particulate_burial_intercept)),
                          Ref(convert(FT, particulate_burial_coefficient)),
                          Ref(convert(FT, particulate_burial_half_saturation)),
                          Ref(convert(FT, maximum_organic_burial_fraction)),
                          Ref(convert(FT, calcite_saturation_threshold)),
                          Ref(convert(FT, saturated_calcite_burial_fraction)),
                          Ref(convert(FT, iron_return_fraction)),
                          carbon_chemistry,
                          calculate_bottom_indices(grid))
end

Adapt.adapt_structure(to, s::BurialSediment) =
    BurialSediment(s.particulate_burial_intercept[],
                   s.particulate_burial_coefficient[],
                   s.particulate_burial_half_saturation[],
                   s.maximum_organic_burial_fraction[],
                   s.calcite_saturation_threshold[],
                   s.saturated_calcite_burial_fraction[],
                   s.iron_return_fraction[],
                   adapt(to, s.carbon_chemistry),
                   adapt(to, s.floor_indices))

Base.summary(::BurialSediment{<:Base.RefValue{FT}}) where FT = "BurialSediment{$FT}"
Base.show(io::IO, s::BurialSediment) = print(io, summary(s))

sinking_floor_flux(sinking::ImplicitSinking, model, sediment) = sinking.open_bottom ? sinking.floor_flux.POP :
    throw(ArgumentError("BurialSediment needs implicitly sinking detritus to have an `open_bottom`: with a closed bottom the POP is all remineralised in the floor cell and none reaches the sediment"))

# the advective flux the model sends through the floor face, which tracer advection does not close at immersed floors
sinking_floor_flux(sinking::ExplicitSinking, model, sediment) =
    KernelFunctionOperation{Center, Center, Nothing}(explicit_floor_flux, model.grid,
                                                     vertical_advection_scheme(model, :POP),
                                                     sinking.sinking_speeds.POP.w,
                                                     model.tracers.POP, sediment.floor_indices)

sinking_floor_flux(sinking, args...) =
    throw(ArgumentError("BurialSediment needs `ImplicitSinking` or `ExplicitSinking` detritus, not $(summary(sinking))"))

# the floor fluxes of the calcium carbonate classes (e.g. soft and hard)
calcium_carbonate_floor_flux(inorganic_carbon::ImplicitCalciumCarbonate) =
    inorganic_carbon.sinking.open_bottom ? inorganic_carbon.sinking.floor_flux :
    throw(ArgumentError("BurialSediment needs `ImplicitCalciumCarbonate` to have an `open_bottom`: with a closed bottom the calcium carbonate all dissolves in the floor cell and none reaches the sediment"))

calcium_carbonate_floor_flux(inorganic_carbon) =
    throw(ArgumentError("BurialSediment needs `ImplicitCalciumCarbonate` inorganic carbon, not $(summary(inorganic_carbon))"))

# the particulate iron reaching the floor, where `SimpleIron` carries it down through an open bottom (otherwise it is
# lost where it is made, or with a closed bottom released in the floor cell)
particulate_iron_floor_flux(iron::SimpleIron{<:Any, <:Any, <:ImplicitSinking}) =
    iron.sinking.open_bottom ? iron.sinking.floor_flux.PFe : nothing

particulate_iron_floor_flux(iron) = nothing

#####
##### Kernel functions
#####

@inline function explicit_floor_flux(i, j, k, grid, advection, w, POP, floor_indices)
    kf = @inbounds floor_indices[i, j, 1]
    return sinking_flux(i, j, kf, grid, advection, w, POP)
end

@inline function organic_burial_fraction(s, F_C)
    a = s.particulate_burial_intercept[]
    b = s.particulate_burial_coefficient[]
    h = s.particulate_burial_half_saturation[]

    return min(s.maximum_organic_burial_fraction[], a + b * F_C^2 / (h + F_C)^2)
end

@inline buried_POP_flux(s, F, R_CP) = organic_burial_fraction(s, R_CP * F) * F

# the calcium carbonate floor flux summed over its classes, which are passed as a `NamedTuple` since a lone `Tuple`
# argument would be taken as all the arguments of a `KernelFunctionOperation`
@inline summed_floor_flux(i, j, floor_fluxes::NamedTuple) = summed_floor_flux(i, j, values(floor_fluxes))

@inline summed_floor_flux(i, j, floor_fluxes::Tuple{Any}) = @inbounds first(floor_fluxes)[i, j, 1]

@inline summed_floor_flux(i, j, floor_fluxes::Tuple) =
    @inbounds first(floor_fluxes)[i, j, 1] + summed_floor_flux(i, j, Base.tail(floor_fluxes))

# the organic phosphorus reaching the floor: the POP and the hard POP carried by the calcium carbonate. It is
# evaluated where it is used: as a `KernelFunctionOperation` nested in another, Oceananigans couldn't infer
# `indices`/`adapt` of the outer one, which allocated megabytes every step
@inline function organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    F_CaCO₃ = summed_floor_flux(i, j, CaCO₃_floor_flux)

    return @inbounds POP_floor_flux[i, j, 1] + hard_organic_ratio(i, j, kf, grid, bgc.inorganic_carbon, bgc, fields) * F_CaCO₃
end

@inline floor_latitude(i, j, kf, grid) = φnode(i, j, kf, grid, Center(), Center(), Face())
@inline floor_latitude(i, j, kf, grid::RectilinearGrid) = zero(grid)
@inline floor_latitude(i, j, kf, grid::ImmersedBoundaryGrid) = floor_latitude(i, j, kf, grid.underlying_grid)

@inline function floor_calcite_saturation(i, j, kf, grid, carbon_chemistry, DIC, Alk, fields)
    z = znode(i, j, kf, grid, Center(), Center(), Face())
    φ = floor_latitude(i, j, kf, grid)
    p = sea_pressure(z, φ)

    # the carbon chemistry takes the in-situ temperature and practical salinity
    Sᴬ = @inbounds fields.S[i, j, kf]
    θ  = θᴾ_from_Θ(max(0, Sᴬ), @inbounds fields.T[i, j, kf])
    T  = in_situ_temperature(Sᴬ, θ, p)
    S  = Sᴬ * oftype(Sᴬ, 35 / 35.16504)

    return @inbounds calcium_carbonate_saturation(carbon_chemistry;
                                                  DIC = DIC[i, j, kf], Alk = Alk[i, j, kf],
                                                  T, S,
                                                  phosphate = fields.PO₄[i, j, kf],
                                                  water_pressure = p / 10)
end

@inline buried_calcite_fraction(s, Ω) =
    ifelse(Ω > s.calcite_saturation_threshold[], s.saturated_calcite_burial_fraction[], zero(Ω))

@inline floor_particulate_iron(i, j, grid, ::Nothing) = zero(grid)
@inline floor_particulate_iron(i, j, grid, particulate_iron_floor_flux) = @inbounds particulate_iron_floor_flux[i, j, 1]

# the iron reaching the floor that is not released with the remineralised organic matter: that of the buried organic
# matter (organic floor flux `F`, mmol P m⁻² s⁻¹) and the particulate iron (mmol Fe m⁻² s⁻¹)
@inline function unremineralised_iron_floor_flux(i, j, kf, grid, s, bgc, fields, F, particulate_iron_floor_flux)
    R_FeP = iron_ratio(i, j, kf, grid, bgc.plankton, bgc, fields)
    R_CP = carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields)

    return R_FeP * buried_POP_flux(s, F, R_CP) + floor_particulate_iron(i, j, grid, particulate_iron_floor_flux)
end

#####
##### Tendencies
#####

@inline add_carbonate_tendencies!(::Tuple{}, args...) = nothing

@inline function add_carbonate_tendencies!(carbonates, i, j, kf, grid, s, fields, organic_DIC, organic_Alk, F_CaCO₃, Δr)
    c = first(carbonates)

    Ω = floor_calcite_saturation(i, j, kf, grid, s.carbon_chemistry, c.DIC, c.Alk, fields)
    C = (1 - buried_calcite_fraction(s, Ω)) * F_CaCO₃

    @inbounds begin
        c.G_DIC[i, j, kf] += (organic_DIC + C) / Δr
        c.G_Alk[i, j, kf] += (2C - organic_Alk) / Δr
    end

    return add_carbonate_tendencies!(Base.tail(carbonates), i, j, kf, grid, s, fields, organic_DIC, organic_Alk, F_CaCO₃, Δr)
end

@inline add_iron_tendency!(::Nothing, args...) = nothing

# the iron of the organic matter remineralised in the floor cell (`Fr`), and the returned fraction of the rest
@inline function add_iron_tendency!(G_Fe, i, j, kf, grid, s, bgc, fields, F, Fr, particulate_iron_floor_flux, Δr)
    R_FeP = iron_ratio(i, j, kf, grid, bgc.plankton, bgc, fields)
    unremineralised = unremineralised_iron_floor_flux(i, j, kf, grid, s, bgc, fields, F, particulate_iron_floor_flux)

    @inbounds G_Fe[i, j, kf] += (R_FeP * Fr + s.iron_return_fraction[] * unremineralised) / Δr

    return nothing
end

@kernel function _add_sediment_tendencies!(G_PO₄, G_O₂, G_Fe, carbonates, grid, s, bgc, fields, O₂,
                                           POP_floor_flux, CaCO₃_floor_flux, particulate_iron_floor_flux)
    i, j = @index(Global, NTuple)

    kf = @inbounds s.floor_indices[i, j, 1]
    F = organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    F_CaCO₃ = summed_floor_flux(i, j, CaCO₃_floor_flux)

    R_CP = carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields)
    R_AlkP = nitrogen_ratio(i, j, kf, grid, bgc.plankton, bgc, fields) + 1
    R_OP = (bgc.oxygen.production_oxygen_carbon_ratio + bgc.oxygen.nitrification_oxygen_carbon_ratio) * R_CP

    Fr = F - buried_POP_flux(s, F, R_CP)

    Δr = Δrᶜᶜᶜ(i, j, kf, grid)

    @inbounds begin
        G_PO₄[i, j, kf] += Fr / Δr
        # with the O₂ model's low oxygen limit the remineralisation at the floor takes no O₂ where the bottom water has
        # none to spare, as in the water (the PO₄, DIC and alkalinity are released all the same)
        G_O₂[i, j, kf] -= oxygen_consumption_fraction(bgc.oxygen.low_oxygen_limit, O₂[i, j, kf]) * R_OP * Fr / Δr
    end

    add_iron_tendency!(G_Fe, i, j, kf, grid, s, bgc, fields, F, Fr, particulate_iron_floor_flux, Δr)
    add_carbonate_tendencies!(carbonates, i, j, kf, grid, s, fields, R_CP * Fr, R_AlkP * Fr, F_CaCO₃, Δr)
end

function update_tendencies!(bgc, sediment::BurialSediment, model)
    underlying = bgc.underlying_biogeochemistry

    grid = model.grid
    tracers = model.tracers
    Gⁿ = model.timestepper.Gⁿ

    POP_floor_flux = sinking_floor_flux(underlying.detritus.sinking, model, sediment)
    CaCO₃_floor_flux = calcium_carbonate_floor_flux(underlying.inorganic_carbon)
    particulate_floor_flux = particulate_iron_floor_flux(underlying.nutrients.iron)

    carbonates = map(r -> (G_DIC = Gⁿ[r.DIC], G_Alk = Gⁿ[r.Alk], DIC = tracers[r.DIC], Alk = tracers[r.Alk]),
                     carbonate_replicates(underlying.inorganic_carbon))

    G_Fe = :Fe in keys(Gⁿ) ? Gⁿ.Fe : nothing

    launch!(architecture(grid), grid, :xy, _add_sediment_tendencies!,
            Gⁿ.PO₄, Gⁿ.O₂, G_Fe, carbonates, grid, sediment, underlying, tracers[(:T, :S, :PO₄)], tracers.O₂,
            POP_floor_flux, CaCO₃_floor_flux, particulate_floor_flux)

    return nothing
end

update_biogeochemical_state!(model, ::BurialSediment) = nothing

#####
##### Diagnostics (mmol m⁻² s⁻¹, positive out of the ocean), computed only when output
#####

@inline function organic_burial_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    F = organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)

    return buried_POP_flux(s, F, carbon_ratio(i, j, kf, grid, bgc.plankton, bgc, fields))
end

# the organic phosphorus reaching the floor (the POP and the hard POP carried by the calcium carbonate), of which
# `organic_burial_diagnostic` is the buried part
@inline function organic_floor_flux_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    return organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)
end

@inline function calcite_saturation_diagnostic(i, j, k, grid, s, DIC, Alk, fields)
    kf = @inbounds s.floor_indices[i, j, 1]
    return floor_calcite_saturation(i, j, kf, grid, s.carbon_chemistry, DIC, Alk, fields)
end

@inline function iron_burial_diagnostic(i, j, k, grid, s, bgc, fields, POP_floor_flux, CaCO₃_floor_flux, particulate_iron_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    F = organic_floor_flux(i, j, kf, grid, bgc, fields, POP_floor_flux, CaCO₃_floor_flux)

    return (1 - s.iron_return_fraction[]) * unremineralised_iron_floor_flux(i, j, kf, grid, s, bgc, fields, F, particulate_iron_floor_flux)
end

@inline calcite_floor_flux_diagnostic(i, j, k, grid, CaCO₃_floor_flux) = summed_floor_flux(i, j, CaCO₃_floor_flux)

@inline function calcite_burial_diagnostic(i, j, k, grid, s, DIC, Alk, fields, CaCO₃_floor_flux)
    kf = @inbounds s.floor_indices[i, j, 1]
    F_CaCO₃ = summed_floor_flux(i, j, CaCO₃_floor_flux)

    Ω = floor_calcite_saturation(i, j, kf, grid, s.carbon_chemistry, DIC, Alk, fields)

    return buried_calcite_fraction(s, Ω) * F_CaCO₃
end

"""
    sediment_diagnostics(model)

The organic phosphorus burial (mmol P m⁻² s⁻¹, of the POP and the hard POP carried by the calcium carbonate) of
`model`'s `BurialSediment` and the organic phosphorus floor flux it is taken from (their ratio is the fraction buried,
`maximum_organic_burial_fraction` where the burial is capped), the iron burial (mmol Fe m⁻² s⁻¹, where the model has iron), the calcium carbonate floor flux
(mmol CaCO₃ m⁻² s⁻¹, shared by the carbonate system replicates), and the calcium carbonate burial
(mmol CaCO₃ m⁻² s⁻¹) and floor Ω_calcite of each replicate, as 2D `KernelFunctionOperation`s.
"""
function sediment_diagnostics(model)
    bgc = model.biogeochemistry
    s = bgc.sediment
    underlying = bgc.underlying_biogeochemistry
    grid = model.grid
    tracers = model.tracers
    fields = tracers[(:T, :S, :PO₄)]
    POP_floor_flux = sinking_floor_flux(underlying.detritus.sinking, model, s)
    CaCO₃_floor_flux = calcium_carbonate_floor_flux(underlying.inorganic_carbon)

    organic_P_burial = KernelFunctionOperation{Center, Center, Nothing}(organic_burial_diagnostic, grid,
                                                                        s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux)

    organic_P_floor_flux = KernelFunctionOperation{Center, Center, Nothing}(organic_floor_flux_diagnostic, grid,
                                                                            s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux)

    iron = :Fe in keys(tracers) ?
        (; Fe_burial = KernelFunctionOperation{Center, Center, Nothing}(iron_burial_diagnostic, grid,
                                                                        s, underlying, fields, POP_floor_flux, CaCO₃_floor_flux,
                                                                        particulate_iron_floor_flux(underlying.nutrients.iron))) :
        NamedTuple()

    CaCO₃_floor_flux_map = KernelFunctionOperation{Center, Center, Nothing}(calcite_floor_flux_diagnostic, grid,
                                                                            CaCO₃_floor_flux)

    replicate_diagnostics = map(carbonate_replicates(underlying.inorganic_carbon)) do r
        DIC, Alk = tracers[r.DIC], tracers[r.Alk]

        calcite_burial = KernelFunctionOperation{Center, Center, Nothing}(calcite_burial_diagnostic, grid,
                                                                          s, DIC, Alk, fields, CaCO₃_floor_flux)

        Ω_calcite = KernelFunctionOperation{Center, Center, Nothing}(calcite_saturation_diagnostic, grid,
                                                                     s, DIC, Alk, fields)

        NamedTuple{(Symbol(:CaCO₃_burial, r.suffix), Symbol(:Ω_calcite, r.suffix))}((calcite_burial, Ω_calcite))
    end

    return merge((; organic_P_burial, organic_P_floor_flux), iron, (; CaCO₃_floor_flux = CaCO₃_floor_flux_map), replicate_diagnostics...)
end
