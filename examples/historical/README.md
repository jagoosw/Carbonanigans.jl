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

and then each later stage, as the job file's header lists them. The ERA5 stages also need `CDSAPI` in the environment.

The directories are Carbonanigans's (`auto_config_directories!`); none of the following is in this repository:

| What | Where the script looks |
|---|---|
| the spin-up's fixed phase: its checkpoints (`examples/preindustrial_spinup`) | `Carbonanigans.output_dir[]/pi_spinup/fixed` |
| the physics reset state: the checkpoint at 12240 days of the JRA55-do 1958--1968 physics loop (`orca_checkpoint_iteration*.jld2`; in the checkpoints record below) | `Carbonanigans.OMIP_RESTART_DIR[]` |
| JRA55-do, the salinity restoring and chlorophyll climatologies | `Carbonanigans.forcing_dir[]`, `restoring_dir[]` (see Forcing data in the docs) |
| ERA5 2020--2025 (from the Copernicus Climate Data Store) | `Carbonanigans.bgc_dir[]/ERA5` |

Downloaded on first use, into `Carbonanigans.bgc_dir[]`: the initial biogeochemical fields, the corrected river loads,
the sedimentary iron source and the ERA5 → JRA55-do correction file, from the
[Carbonanigans v0.0.1 forcing data](https://doi.org/10.5281/zenodo.24958800) record, and CESM2's aerosol deposition,
from NCAR. The checkpoints the runs made, to start from without repeating what came before, are in the
[Carbonanigans v0.0.1 checkpoints](https://doi.org/10.5281/zenodo.24959232) record, which says where each goes.

The atmospheric CO₂ record is this repository's (`data/gcb_atmospheric_co2`), and the output is in
`Carbonanigans.output_dir[]/historical/<STAGE>`.
