# The OAEMIP historical runs

`historical.jl` is the script the OAEMIP historical runs were made with (preindustrial spin-up to the end of 2025, with
the alkalinity releases of 1997, 1999 and 2003 in carbonate system replicates), as it was run from the OAEMIP
repository, with its imports changed to this package's and its options fixed at what the runs had. Its header describes the stages, clocks and settings.
`historical_outputs.jl` (the output) and `historical_era5.jl` (the forcing of the ERA5 stages) are included by it, and
`historical.sbatch` is the job file, with the order of the stages.

In this form the scripts have been parsed and their imports checked against the pinned environment; they have not been
run from this repository.

The only setting is `STAGE`; everything else is what the runs had.

## What a run needs

On a GPU, from the repository's root, with the environment of the pinned `[sources]` (see the main README):

    STAGE=industrial sbatch examples/historical/historical.sbatch

and then each later stage, as the job file's header lists them. The ERA5 stages also need `CDSAPI` in the environment,
which is not one of Carbonanigans's dependencies: add it to the project.

The directories are Carbonanigans's (`auto_config_directories!`); none of the following is in this repository:

| What | Where the script looks |
|---|---|
| the spin-up's fixed phase: its checkpoints (`examples/preindustrial_spinup`) | `Carbonanigans.output_dir[]/pi_spinup/fixed` |
| the physics reset state: the checkpoint at 12240 days of the JRA55-do 1958--1968 physics loop (`orca_checkpoint_iteration*.jld2`; coming soon in the checkpoints record) | `Carbonanigans.OMIP_RESTART_DIR[]` |
| JRA55-do, the salinity restoring and chlorophyll climatologies | `Carbonanigans.forcing_dir[]`, `restoring_dir[]` (see Forcing data in the docs) |
| ECCO4 sea ice, which `forced_ocean_simulation` sets before the checkpoint replaces it (needs NASA Earthdata credentials: `ECCO_USERNAME` and `ECCO_PASSWORD`) | `Carbonanigans.restoring_dir[]` |
| ERA5 2020--2025 (from the Copernicus Climate Data Store; there is no download script here, and the run stops at the first missing file) | `Carbonanigans.bgc_dir[]/ERA5` |

Downloaded on first use, into `Carbonanigans.bgc_dir[]`: the initial biogeochemical fields, the corrected river loads,
the sedimentary iron source and the ERA5 → JRA55-do correction file, from the
[Carbonanigans v0.0.1 forcing data](https://doi.org/10.5281/zenodo.24958800) record, and CESM2's aerosol deposition,
from NCAR. A record of the checkpoints the runs made, to start from without repeating what came before, is coming
soon.

Two things are not provided: no script here makes the physics reset state (`examples/1degree_spinup.jl` is the
1958--2018 physics spin-up, not the 1958--1968 loop), and the scripts are for the 1° grid only, because the sedimentary
iron source is built for it.

The atmospheric CO₂ record is this repository's (`data/gcb_atmospheric_co2`), and the output is in
`Carbonanigans.output_dir[]/historical/<STAGE>`.
