# Ready a picked-up simulation's output files for appending (from OAEMIP's scripts/pickup_output.jl).
#
# On `set!(simulation; checkpoint = ...)` each output writer is pointed back at the part file it was writing when the
# checkpoint was taken. NumericalOcean's `omip_diagnostics!` builds its writers with `overwrite_files = true`, which
# deletes that file when the simulation initialises, so the writers are switched to append. A job that stopped itself
# on a checkpoint (`wall_time_limit` and `checkpoint_at_end`) left nothing after it; a job that was killed left the
# outputs it wrote after its last checkpoint, which the picked-up run writes again and JLD2 will not overwrite, so
# they are removed from the current part, and any later part file is renamed `*.after_checkpoint`.

using JLD2: jldopen
using Oceananigans.OutputWriters: JLD2Writer, filepath_for_part

"""
    prepare_output_for_pickup!(simulation)

Call after `set!(simulation; checkpoint = ...)` and before `run!`.
"""
function prepare_output_for_pickup!(simulation)
    iteration = simulation.model.clock.iteration

    for writer in values(simulation.output_writers)
        jld2_writer = writer isa AsyncJLD2Writer ? writer.writer : writer
        jld2_writer isa JLD2Writer || continue

        jld2_writer.overwrite_files = false
        restore_first_part!(jld2_writer)
        set_aside_later_parts!(jld2_writer)
        remove_outputs_after!(jld2_writer.filepath, iteration)
    end

    return nothing
end

# A split after the checkpoint renamed the unsplit file to `_part1`, but the restored writer (part 1) writes the
# unsplit name
function restore_first_part!(writer)
    part1_path = replace(writer.filepath, r".jld2$" => "_part1.jld2")
    if writer.part == 1 && !isfile(writer.filepath) && isfile(part1_path)
        @info "Pickup: renaming $part1_path back to $(writer.filepath)"
        mv(part1_path, writer.filepath)
    end
    return nothing
end

function set_aside_later_parts!(writer)
    part = writer.part + 1
    while isfile(filepath_for_part(writer.filepath, part))
        path = filepath_for_part(writer.filepath, part)
        @info "Pickup: $path was started after the checkpoint; renaming it $path.after_checkpoint"
        mv(path, path * ".after_checkpoint"; force = true)
        part += 1
    end
    return nothing
end

function remove_outputs_after!(path, iteration)
    isfile(path) || return nothing

    removed = 0
    jldopen(path, "r+") do file
        haskey(file, "timeseries") || return nothing
        for name in keys(file["timeseries"]), key in keys(file["timeseries/$name"])
            output_iteration = tryparse(Int, key)
            (isnothing(output_iteration) || output_iteration <= iteration) && continue
            delete!(file, "timeseries/$name/$key")
            removed += 1
        end
    end

    removed > 0 && @info "Pickup: removed $removed outputs written after iteration $iteration from $path"

    return nothing
end
