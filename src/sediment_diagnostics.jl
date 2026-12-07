using Oceananigans: Oceananigans, Integral, JLD2Writer, AveragedTimeInterval, TimeInterval
using Oceananigans.Units: days

"""
    sediment_diagnostics!(simulation; kwargs...)

Add output writers for the `BurialSediment` of `simulation`'s ocean: maps of the organic phosphorus burial
(mmol P m⁻² s⁻¹, of the POP and the hard POP carried by the calcium carbonate) and floor flux, the calcium carbonate floor flux (mmol CaCO₃ m⁻² s⁻¹) and, for each carbonate system replicate,
the calcium carbonate burial (mmol CaCO₃ m⁻² s⁻¹) and floor Ω_calcite (see [`sediment_diagnostics`](@ref)), and
the global burial and floor fluxes (mmol s⁻¹) in double precision. Burial is positive out of the
ocean. Call it alongside NumericalOcean's `oaemip_diagnostics!`, before its `checkpointer!`.
With `neritic_sink`, a `NeriticCalciteSink`, its global rate is also saved (`_bgc_neritic_sink_integrals`, mmol CaCO₃ s⁻¹).
"""
function sediment_diagnostics!(simulation;
                               averaging_interval = 15days,
                               averaging_stride = 1,
                               output_dir = NumericalOcean.output_dir[],
                               filename_prefix = "omip",
                               file_splitting_interval = 360days,
                               neritic_sink = nothing,
                               async = false)

    ocean = simulation.model.ocean.model
    maps = sediment_diagnostics(ocean)

    # the global burial, to budget against the rivers, and the calcium carbonate reaching the floor (not Ω_calcite)
    integrated_names = filter(name -> occursin("burial", string(name)) || name in (:CaCO₃_floor_flux, :organic_P_floor_flux), keys(maps))
    integrals = NamedTuple{integrated_names}(map(name -> Integral(maps[name]), integrated_names))

    maps_writer = JLD2Writer(ocean, maps;
                             including = Symbol[],
                             schedule = AveragedTimeInterval(averaging_interval; stride = averaging_stride),
                             dir = output_dir,
                             filename = filename_prefix * "_bgc_sediment_burial",
                             file_splitting = TimeInterval(file_splitting_interval),
                             overwrite_files = true)

    add_output_writer!(simulation, :bgc_sediment_burial, maps_writer; async)

    integrals_writer = JLD2Writer(ocean, integrals;
                                  including = Symbol[],
                                  array_type = Array{Float64},
                                  schedule = AveragedTimeInterval(averaging_interval; stride = averaging_stride),
                                  dir = output_dir,
                                  filename = filename_prefix * "_bgc_sediment_burial_integrals",
                                  file_splitting = TimeInterval(file_splitting_interval),
                                  overwrite_files = true)

    add_output_writer!(simulation, :bgc_sediment_burial_integrals, integrals_writer; async)

    # the neritic sink's global rate (mmol CaCO₃ s⁻¹), in a file of its own: a run which gains the sink at a pickup has
    # no averaging state for a new output of the writer above in its checkpoint
    if !isnothing(neritic_sink)
        sink_writer = JLD2Writer(ocean, (; neritic_CaCO₃_sink = Integral(neritic_sink.carbon_flux));
                                 including = Symbol[],
                                 array_type = Array{Float64},
                                 schedule = AveragedTimeInterval(averaging_interval; stride = averaging_stride),
                                 dir = output_dir,
                                 filename = filename_prefix * "_bgc_neritic_sink_integrals",
                                 file_splitting = TimeInterval(file_splitting_interval),
                                 overwrite_files = true)

        add_output_writer!(simulation, :bgc_neritic_sink_integrals, sink_writer; async)
    end

    return nothing
end
