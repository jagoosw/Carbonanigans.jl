using Oceananigans.Grids: znode, Face
using Oceananigans.Fields: Field
using OceanBioME.Models.NutrientsPlanktonDetritusModels: NutrientsPlanktonDetritus, sinking_particle_mass_flux, stores_sinking_flux
using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels: SimpleIron

import OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels: scavenging_particle_mass_flux, convert_scavenging,
                                                                          validate_iron_scavenging, scavenging_summary

#####
##### MARBL's iron scavenging with the sinking dust in the particle mass, which `ParticleScavenging` leaves out as the
##### model has no dust particles. MARBL (`compute_scavenging`, marbl_interior_tendency_mod.F90) adds
##### `(dust%sflux_in(k) + dust%hflux_in(k)) * dust_Fe_scavenge_scale` to the sinking mass, the dust flux entering level
##### k (g cm⁻² s⁻¹) times 1e9 ng g⁻¹ (marbl_settings_mod.F90). Its dust is deposited at the surface in a soft
##### fraction 1 - γ (dissolving over `dust%diss`, 400 m) and a hard fraction γ (`dust%gamma`, 0.98, over 1.2e6 m,
##### `DECAY_HardDust`), each decaying exponentially (`decay_dust` and `DECAY_HardDust`, whole levels), with the dust's
##### whole mass (not its 3.5 % iron) in the flux. Here the profile is that of the model's dust iron forcing
##### (`IronDustDeposition`: the same γ and lengths, from the same deposition), taken at the top face of the cell, where
##### the other fluxes enter it:
#####
#####     D(z) = D₀ [(1 - γ) exp(z / L) + γ exp(z / L_hard)]    z < 0 (m), at the cell's top face
#####

"""
    DustBallastedScavenging(grid, dust_file; free_rate = 22, bound_rate = 1.2, hard_fraction = 0.987,
                            dissolution_length = 400, hard_dissolution_length = 1.2e6)

A `SimpleIron` scavenging as `ParticleScavenging` (free and ligand-bound iron removed at
`(free_rate × Fe′ + bound_rate × FeL) × M` per year, rates per ng cm⁻² s⁻¹ of sinking particles) whose sinking mass
`M` also counts the sinking dust, as MARBL does: the surface deposition `surface_dust` (kg m⁻² s⁻¹) in `dust_file`
(scripts/build_surface_dust.jl), `D₀` = 1e8 × that in ng cm⁻² s⁻¹, falls through the column as
`D₀ [(1 - hard_fraction) exp(z / dissolution_length) + hard_fraction exp(z / hard_dissolution_length)]` at the
cell's top face `z` (m, negative down). Give the dust iron forcing's `hard_fraction` and `dissolution_length`
(`InterpolatedIronDust`) so that the dust's mass and its dissolved iron agree.
"""
struct DustBallastedScavenging{FT, D}
                  free_rate :: FT # yr⁻¹ (ng cm⁻² s⁻¹)⁻¹
                 bound_rate :: FT # yr⁻¹ (ng cm⁻² s⁻¹)⁻¹
              hard_fraction :: FT # γ
         dissolution_length :: FT # L, m
    hard_dissolution_length :: FT # L_hard, m
               surface_dust :: D  # D₀, kg m⁻² s⁻¹
end

const kg_m⁻²_s⁻¹_to_ng_cm⁻²_s⁻¹ = 1e8 # 1 kg m⁻² = 1e3 g / 1e4 cm² = 0.1 g cm⁻² = 1e8 ng cm⁻²

DustBallastedScavenging(grid, dust_file::AbstractString; kwargs...) =
    DustBallastedScavenging(grid, sediment_iron_field(grid, dust_file, "surface_dust", 1); kwargs...) # the same file layout

"""
    DustBallastedScavenging(grid, surface_dust::Field; kwargs...)

As above with the surface dust deposition (kg m⁻² s⁻¹) a 2D `Field` on `grid`, read as it is at each evaluation:
the surface dust that the dust iron forcing interpolates in time (`InterpolatedIronDust(series).deposition.dust_deposition`),
so that the scavenging sees the same dust, through the seasons and the years, as the iron dissolving from it.
"""
function DustBallastedScavenging(grid, surface_dust::Field;
                                 free_rate = 22, bound_rate = 1.2,
                                 hard_fraction = 0.987, dissolution_length = 400, hard_dissolution_length = 1.2e6)
    FT = eltype(grid)

    return DustBallastedScavenging(convert(FT, free_rate), convert(FT, bound_rate), convert(FT, hard_fraction),
                                   convert(FT, dissolution_length), convert(FT, hard_dissolution_length),
                                   surface_dust)
end

Adapt.adapt_structure(to, s::DustBallastedScavenging) =
    DustBallastedScavenging(s.free_rate, s.bound_rate, s.hard_fraction, s.dissolution_length,
                            s.hard_dissolution_length, adapt(to, s.surface_dust))

convert_scavenging(FT, s::DustBallastedScavenging) = s

scavenging_summary(s::DustBallastedScavenging) =
    string("MARBL-like with dust (hard fraction ", s.hard_fraction, ", lengths ", s.dissolution_length, " and ",
           s.hard_dissolution_length, " m)",
           ", free iron ", s.free_rate, " and bound iron ", s.bound_rate, " yr⁻¹ (ng cm⁻² s⁻¹)⁻¹ of sinking particles")

validate_iron_scavenging(::SimpleIron{<:Any, <:DustBallastedScavenging}, detritus) =
    stores_sinking_flux(detritus) ||
        throw(ArgumentError("`DustBallastedScavenging` needs detritus that sinks implicitly and stores its flux, got $(summary(detritus))"))

# the sinking dust mass flux (ng cm⁻² s⁻¹) entering the cell, at its top face
@inline function dust_mass_flux(i, j, k, grid, s::DustBallastedScavenging)
    D₀ = @inbounds s.surface_dust[i, j, 1] * convert(eltype(grid), kg_m⁻²_s⁻¹_to_ng_cm⁻²_s⁻¹)
    z = znode(i, j, k + 1, grid, Center(), Center(), Face())

    return D₀ * ((1 - s.hard_fraction) * exp(z / s.dissolution_length) + s.hard_fraction * exp(z / s.hard_dissolution_length))
end

@inline function scavenging_particle_mass_flux(i, j, k, grid, s::DustBallastedScavenging, bgc::NutrientsPlanktonDetritus{FT}, fields) where FT
    organic = sinking_particle_mass_flux(i, j, k, grid, bgc.detritus, bgc) # ng cm⁻² s⁻¹

    return organic +
           sinking_particle_mass_flux(i, j, k, grid, bgc.inorganic_carbon, bgc) +
           dust_mass_flux(i, j, k, grid, s)
end
