# The inputs which have no source to download them from, in the "Carbonanigans v0.0.1 forcing data" record on Zenodo

using Downloads: Downloads
using Tar: Tar
using Oceananigans.DistributedComputations: @root

const FORCING_DATA_DOI = "10.5281/zenodo.24958800"

forcing_data_url(name) = "https://zenodo.org/api/records/24958800/files/$name/content"

"""
    download_forcing_data(name, path)

Download the file `name` of the Carbonanigans forcing data record (doi:$FORCING_DATA_DOI) to `path`, unless there is
a file there already, and return `path`.
"""
function download_forcing_data(name, path; kwargs...)
    @root if !isfile(path)
        mkpath(dirname(path))
        @info "Downloading $name of the Carbonanigans forcing data (doi:$FORCING_DATA_DOI) to $path..."

        partial = path * ".part"
        Downloads.download(forcing_data_url(name), partial; kwargs...)
        mv(partial, path; force = true)
    end

    return path
end

const CORRECTED_RIVER_DIRECTORY = "r2o_river_inputs_1901_2024_p_total_alk_gems_poc_arctic"

"""
    corrected_river_directory()

The directory of the corrected RivR2O river loads in `bgc_dir[]`, downloaded (`rivers.tar`, 2 GB) and unpacked if it is
not there.
"""
function corrected_river_directory()
    directory = joinpath(bgc_dir[], CORRECTED_RIVER_DIRECTORY)

    @root if !isdir(directory)
        archive = download_forcing_data("rivers.tar", joinpath(bgc_dir[], "rivers.tar"))

        # the archive holds the directory itself
        unpacked = Tar.extract(archive, mktempdir(bgc_dir[]))
        mv(joinpath(unpacked, CORRECTED_RIVER_DIRECTORY), directory)
        rm(unpacked; recursive = true)
        rm(archive)
    end

    return directory
end
