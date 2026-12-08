using OceanBioME: DiscreteBiogeochemistry, NutrientsPlanktonDetritus
using NumericalEarth.Oceans: RiverConcentration
using Oceananigans.Units: day

import NumericalEarth.Oceans: default_freshwater_tracer_content

# Riverine iron is only carried by river runoff (not rain, snow or melt), at 0.01 mmol Fe / m³
default_freshwater_tracer_content(::Val{:Fe}, ::DiscreteBiogeochemistry) =
    RiverConcentration(convert(Oceananigans.defaults.FloatType, 0.01))

# Compute every NutrientsPlanktonDetritus transition in its own kernel rather than inline in the tracer tendency
Oceananigans.Biogeochemistry.separate_tracer_transitions(bgc::DiscreteBiogeochemistry{<:NutrientsPlanktonDetritus}) =
    Oceananigans.Biogeochemistry.required_biogeochemical_tracers(bgc)

"""
    oaemip_biogeochemistry(grid; kwargs...)

The OAEMIP biogeochemistry, with the parameters of the OAEMIP historical runs by default: `MITgcmDIC` with implicit productivity, light attenuated by the radiation model's
chlorophyll climatology, and particulate organic phosphorus and calcium carbonate (carrying MARBL's hard POC)
sinking implicitly, with MARBL's dissolution length scales (see `src/dissolution_length.jl`), out of an open bottom into a
[`BurialSediment`](@ref). Pass it to Carbonanigans's `forced_ocean_simulation`, which adds the rivers, iron dust
and gas exchange and initialises the tracers from the climatology.

Keyword Arguments
=================
- `maximum_community_productivity`: mmol P m⁻³ s⁻¹ (default 10 mmol P m⁻³ per 360 day year; the MITgcm DIC
  default is 2, but our light and nutrient limitation differ)
- `dissolved_fraction_of_waste`: the fraction of the community productivity which becomes DOP rather than POP
  (default 0.57; MITgcm DIC's is 0.67)
- `dissolved_remineralisation_rate`: of the DOP, 1/s (default 1 / 180 days, MITgcm DIC's)
- `calcium_carbonate_rain_ratio`: the calcium carbonate formed per carbon of the community productivity (all of it,
  not only the part which becomes POP), mol CaCO₃ / mol C: a number (`ImplicitProductivity`'s is 0.07), or
  OceanBioME's `GrowthDependentRainRatio`, which varies it in every cell with the productivity's limitation and the
  temperature (default, with a ceiling of 0.055 and a growth to grazing ratio of 2)
- `calcium_carbonate_particulate_fraction`: the fraction of the calcium carbonate formed (rain ratio × primary
  production) which sinks, the rest dissolving where it forms (default MARBL's 1 - `f_graze_CaCO3_remin`, 0.67)
- `hard_organic_carbon_ratio`: the organic carbon carried by the sinking calcium carbonate, mol C / mol CaCO₃,
  as MARBL's hard POC (default MARBL's `parm_hPOC_CaCO3_ratio`, 0.01 g C / g CaCO₃ = 0.01 × 100.09 / 12.01); its
  production is taken out of the POP production, it remineralises with the calcium carbonate's dissolution, and
  its floor flux is buried or remineralised by the `BurialSediment` with the POP's. 0 turns it off
- `carbonate_replicates`: the number of carbonate systems (`ImplicitCalciumCarbonate(grid; replicates = n)`
  names them `DIC1`, `Alk1`, ... when `n > 1`, and `forced_ocean_simulation` gives each the same rivers and
  initial conditions)
- `POP_dissolution_length`: m (default MARBL's soft POC profile from a 100 m base length with the factors 1, 1.8, 4.7
  and 4.8 at 100, 250, 500 and 1000 m and 2.6 at low O₂)
- `calcium_carbonate_dissolution_length`: m (default MARBL's soft CaCO₃, `MARBLDissolutionLength(FT; base_length = 500)`)
- `hard_calcium_carbonate_dissolution_length`: m (default MARBL's 40 000 m)
- `hard_calcium_carbonate_fraction`: the fraction of the calcium carbonate production which is hard (default
  MARBL's `parm_CaCO3_gamma`, 0.02)
- `iron_scavenging`: the `SimpleIron` scavenging (default [`DustBallastedScavenging`](@ref) with MARBL's rates, a hard
  fraction of 0.98 and a dissolution length of 400 m: MARBL's scavenging of free and ligand-bound iron in proportion
  to the sinking particle mass, the sinking dust included. Its surface dust is zero until something fills it:
  `forced_ocean_simulation`'s iron forcing gives it the dust the iron dissolves from. OceanBioME's
  `ParticleScavenging` leaves the dust out; a number (1/s) instead scavenges only the free iron at that rate,
  MITgcm DIC's 0.19 / 360 days, under which dust iron builds up to the ~1 nM ligand total)
- `iron_ratio`: the plankton's Fe:P, mol Fe / mol P: a number (MITgcm DIC's is 4.68e-4), or an `IronQuota`, a Fe:P
  varying with the dissolved iron (MARBL's `gQfe`) carried only by the particulate iron, the DOP and POP then
  carrying no iron (default, between 2.7e-6 × 117 and 0.004095, saturating at 0.3e-3 mmol Fe m⁻³)
- `light_half_saturation`: of the productivity's light limitation PAR / (PAR + kₗ), W m⁻² (default 20)
- `iron_half_saturation`: of the productivity's iron limitation Fe / (Fe + k_Fe), mmol Fe m⁻³ (default
  `ImplicitProductivity`'s 1e-4, 0.1 nM)
- `phosphate_half_saturation`: of its phosphate limitation PO₄ / (PO₄ + k_P), mmol P m⁻³ (default
  `ImplicitProductivity`'s 0.5)
- `total_ligand`: the `SimpleIron` total ligand, mmol m⁻³ (1e-3 is 1 nM), or a `PrognosticLigand` for MARBL's
  ligand tracer `Lig`, which then needs an initial condition (default, with a dissolved production ratio of 6e-6,
  a degradation ratio of 1.6e-4 and a low ligand threshold of 2e-3 mmol m⁻³)
- `iron_ligand_stability`: the `SimpleIron` ligand stability, m³/mmol (default MARBL's `KFeLig1`, 1e8, with which
  nearly all the iron below the 1 nM ligand total is bound; MITgcm DIC's, for its scavenging rate, is 1e5)
- `sink_particulate_iron`: whether the particulate iron (`PFe`: the scavenged iron and, with an `IronQuota`, the
  plankton's) sinks with the POP (over `POP_dissolution_length`) and is released as dissolved iron where the POP is
  remineralised, as MARBL's particulate iron, out of the open bottom into the sediment, which buries it or returns
  `iron_return_fraction` of it (default `true`; `false` loses it where it is made)
- `oxygen_phosphorus_ratio`: the O₂ consumed for each P remineralised (and produced for each fixed), mol O₂ / mol P,
  in the water and at the sea floor (default 170, as MITgcm's DIC package (R_OP), Anderson and Sarmiento (1994)
  (170 ± 10) and MARBL (138 + 2 × 16)). `nothing` leaves OceanBioME's `MITgcmDIC` preset as it is, which adds its 170
  and the N : P of 16 to 186
- `low_oxygen_limit`: the O₂ (mmol m⁻³) at and below which remineralisation, in the water and at the sea floor, takes
  no O₂, rising linearly to all of it at twice the limit (OceanBioME's `Oxygen`; default 5, MARBL's). `nothing`:
  no limit, and the O₂ can be driven below zero
- `sediment`: default a `BurialSediment` which buries CaCO₃ where the bottom water's Ω_calcite is above 0.8 and
  whose organic burial has a half saturation of 0.98 mmol C m⁻² d⁻¹, which the runs' spin-up tuned to its rivers
"""
function oaemip_biogeochemistry(grid;
                                maximum_community_productivity = 10 / (360 * day),
                                dissolved_fraction_of_waste = 0.57,
                                dissolved_remineralisation_rate = 1 / (6 * 30 * day),
                                calcium_carbonate_rain_ratio = GrowthDependentRainRatio(; maximum_ratio = 0.055, growth_grazing_ratio = 2),
                                calcium_carbonate_particulate_fraction = 0.67,
                                hard_organic_carbon_ratio = 0.01 * 100.09 / 12.01,
                                carbonate_replicates = 1,
                                POP_dissolution_length = MARBLDissolutionLength(eltype(grid); base_length = 100.0,
                                                                                scale_factors = (1.0, 1.8, 4.7, 4.8), # at 100, 250, 500, 1000 m
                                                                                low_oxygen_factor = 2.6),
                                calcium_carbonate_dissolution_length = MARBLDissolutionLength(eltype(grid); base_length = 500),
                                hard_calcium_carbonate_dissolution_length = 40000,
                                hard_calcium_carbonate_fraction = 0.02,
                                iron_scavenging = DustBallastedScavenging(grid, Field{Center, Center, Nothing}(grid);
                                                                          hard_fraction = 0.98, dissolution_length = 400),
                                iron_ratio = IronQuota(; maximum_ratio = 0.004095, minimum_ratio = 2.7e-6 * 117, saturating_iron = 0.3e-3),
                                light_half_saturation = 20.0,
                                iron_half_saturation = 1e-4,
                                phosphate_half_saturation = 0.5,
                                total_ligand = PrognosticLigand(eltype(grid); dissolved_production_ratio = 6e-6, degradation_ratio = 1.6e-4,
                                                                              low_ligand_threshold = 2e-3),
                                iron_ligand_stability = 1e8,
                                sink_particulate_iron = true,
                                oxygen_phosphorus_ratio = 170.0,
                                low_oxygen_limit = 5.0,
                                sediment = BurialSediment(grid; calcite_saturation_threshold = 0.8,
                                                                particulate_burial_half_saturation = 1.1342821882773497e-5)) # mmol C m⁻² s⁻¹
    FT = eltype(grid)

    surface_PAR = PARFromShortwave(grid)
    light_attenuation = PrescribedAttenuationPAR(grid, surface_PAR;
                                                 attenuation = PrescribedChlorophyllAttenuation(first_color_fraction = 0.0),
                                                 attenuation_discrete_form = true)

    plankton = ImplicitProductivity(FT;
                                    maximum_community_productivity,
                                    dissolved_fraction_of_waste,
                                    light_half_saturation,
                                    carbon_ratio = 117.0,         # mol C / mol P
                                    rain_ratio = calcium_carbonate_rain_ratio, # mol CaCO₃ / mol C
                                    iron_ratio,
                                    nutrient_half_saturations = (phosphate = phosphate_half_saturation, nitrate = 7.17, iron = iron_half_saturation))

    # MITgcmDIC's detritus, but sinking implicitly over `POP_dissolution_length`
    detritus = DissolvedParticulate(grid, :DOP, :POP;
                                    dissolved_remineralisation_rate,
                                    dissolved_fraction_of_remineralisation = 0.0,
                                    dissolution_lengths = (; POP = POP_dissolution_length),
                                    implicit_sinking = true,
                                    open_bottom = true,
                                    store_flux = true)

    inorganic_carbon = ImplicitCalciumCarbonate(grid;
                                                replicates = carbonate_replicates,
                                                particulate_fraction = calcium_carbonate_particulate_fraction,
                                                hard_organic_carbon_ratio,
                                                dissolution_lengths = (soft_CaCO₃ = calcium_carbonate_dissolution_length,
                                                                       hard_CaCO₃ = hard_calcium_carbonate_dissolution_length),
                                                production_partitioning = (soft_CaCO₃ = 1 - hard_calcium_carbonate_fraction,
                                                                           hard_CaCO₃ = hard_calcium_carbonate_fraction),
                                                open_bottom = true,
                                                store_flux = true)

    # MITgcmDIC's iron, scavenged by the sinking particles (the stored fluxes above), and carried down with the POP
    particulate_iron_sinking = sink_particulate_iron ?
        ImplicitSinking(grid, (; PFe = POP_dissolution_length); open_bottom = true) : nothing

    iron = SimpleIron{FT}(; scavenging = iron_scavenging, ligand_stability = iron_ligand_stability, total_ligand,
                          sinking = particulate_iron_sinking)

    nutrients = Nutrients(nothing, OceanBioME.PO₄, iron, nothing)

    # the O₂ model multiplies the net production by the sum of its two ratios (a model without nitrogen), and the sediment
    # takes the same sum: all of the ratio is given as the first, with the plankton's 117 C : P
    # (without a ratio, the preset's two with a limit; with neither, the preset's Oxygen as it is)
    production_ratio, nitrification_ratio = isnothing(oxygen_phosphorus_ratio) ? (170 / 117, 16 / 117) : (oxygen_phosphorus_ratio / 117, 0)

    oxygen = isnothing(oxygen_phosphorus_ratio) && isnothing(low_oxygen_limit) ? (;) :
        (; oxygen = OceanBioME.Models.NutrientsPlanktonDetritusModels.Oxygen(FT; production_oxygen_carbon_ratio = production_ratio,
                                                                               nitrification_oxygen_carbon_ratio = nitrification_ratio,
                                                                               low_oxygen_limit))

    return MITgcmDIC(grid;
                     nutrients,
                     plankton,
                     detritus,
                     inorganic_carbon,
                     sediment,
                     light_attenuation,
                     oxygen...)
end
