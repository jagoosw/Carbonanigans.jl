#=
Carbonanigans test suite.

Default run (CPU, offline, no large data):

    julia --project=. test/runtests.jl            # from the repo root
    julia --project=. -e 'using Pkg; Pkg.test()'

Opt-in tests that need the real data (bgc_init.nc, ORCA meshes, JRA55, WOA, ECCO, ...):

    CARBONANIGANS_DATA_TESTS=true  julia --project=. test/runtests.jl   # real bgc_init.nc (local, no download)
    CARBONANIGANS_ORCA_TESTS=true  julia --project=. test/runtests.jl   # ORCA1 grid (downloads the mesh if missing)
    CARBONANIGANS_SMOKE_TESTS=true julia --project=. test/runtests.jl   # builds the full coupled model

See `test_data_dependent.jl` for the extra environment variables they read.
=#

using Test

const TEST_DIR = @__DIR__
const TEST_DATA_DIR = joinpath(TEST_DIR, "data")

# `Carbonanigans.__init__` calls `auto_config_directories!()`, which `mkpath`s `data/...` and
# `output/$USER` relative to the working directory, so load it from a scratch directory.
const ORIGINAL_DIR = pwd()
const SCRATCH_DIR = mktempdir()
cd(SCRATCH_DIR)

using Carbonanigans
using Oceananigans
using Oceananigans.Units
using OceanBioME
using NumericalEarth
using NCDatasets
using Dates

const GO = Carbonanigans

envflag(name) = lowercase(get(ENV, name, "false")) in ("true", "1", "yes")

const RUN_DATA_TESTS  = envflag("CARBONANIGANS_DATA_TESTS")
const RUN_ORCA_TESTS  = envflag("CARBONANIGANS_ORCA_TESTS")
const RUN_SMOKE_TESTS = envflag("CARBONANIGANS_SMOKE_TESTS")

try
    @testset "Carbonanigans" begin
        @testset "data_management.jl"       include("test_data_management.jl")
        @testset "grids.jl"                 include("test_grids.jl")
        @testset "defaults.jl"              include("test_defaults.jl")
        @testset "unified_bgc.jl"           include("test_unified_bgc.jl")
        @testset "river_input.jl"           include("test_river_input.jl")
        @testset "interpolated_iron_dust.jl" include("test_interpolated_iron_dust.jl")
        @testset "biogeochemistry.jl"       include("test_biogeochemistry.jl")
        @testset "light_attenuation.jl"     include("test_light_attenuation.jl")
        @testset "mauna_loa.jl"             include("test_mauna_loa.jl")
        @testset "alkalinity_injection.jl"  include("test_alkalinity_injection.jl")
        @testset "diagnostics.jl"           include("test_diagnostics.jl")
        @testset "forcing_cycles.jl"        include("test_forcing_cycles.jl")
        @testset "restart.jl"               include("test_restart.jl")

        if RUN_DATA_TESTS || RUN_ORCA_TESTS || RUN_SMOKE_TESTS
            @testset "data-dependent (opt-in)" include("test_data_dependent.jl")
        else
            @info "Skipping data-dependent tests; set CARBONANIGANS_DATA_TESTS, CARBONANIGANS_ORCA_TESTS and/or CARBONANIGANS_SMOKE_TESTS=true to run them."
        end
    end
finally
    cd(ORIGINAL_DIR)
end
