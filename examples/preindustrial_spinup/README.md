# The preindustrial spin-up

`preindustrial_spinup.jl` spins up the OAEMIP biogeochemistry to the preindustrial state the historical runs start
from (`examples/historical`): 10 cycles of the 11-year JRA55-do 1958--1968 loop with the sediment burial tuned to the
rivers (`PHASE=tuned`), then 3 cycles with it fixed (`PHASE=fixed`). Its header describes the phases and the physics
reset; `preindustrial_spinup.sbatch` is the job file.

It is OAEMIP's `scripts/pi_spinup.jl` with every option fixed at the final setup. The runs themselves reached that setup
through a chain of branches, so this is not a line-by-line record of them: they had a rain ratio ceiling of 0.0555 for
the first 5 cycles of the tuned phase and 0.055 from then on, where this has 0.055 throughout, and the neritic sink's
rate started from other first guesses on the way (the tuning sets it from the first year). The result should be close
to theirs, not identical. In this form the script has been parsed and its imports checked against the pinned
environment; it has not been run.

## What a run needs

On a GPU, from the repository's root, with the environment of the pinned `[sources]` (see the main README):

    PHASE=tuned sbatch examples/preindustrial_spinup/preindustrial_spinup.sbatch

and then `PHASE=fixed`. The directories are NumericalOcean's (`auto_config_directories!`); none of the following is in
this repository:

| What | Where the script looks |
|---|---|
| the physics reset state: the checkpoint at 12240 days of the JRA55-do 1958--1968 physics loop (`orca_checkpoint_iteration*.jld2`) | `NumericalOcean.OMIP_RESTART_DIR[]` |
| the initial biogeochemical fields with the model's reference density at every depth, `bgc_init.nc` (the runs' "v5") | `NumericalOcean.bgc_dir[]` |
| JRA55-do, the salinity restoring and chlorophyll climatologies | `NumericalOcean.forcing_dir[]`, `restoring_dir[]` (see Forcing data in the docs) |
| the corrected river loads, `r2o_river_inputs_1901_2024_p_total_alk_gems_poc_arctic` (built by `scripts/rivers`) | `NumericalOcean.bgc_dir[]` |
| CESM2's aerosol deposition | `NumericalOcean.bgc_dir[]/aerosol_deposition` |
| the sedimentary iron source, `sediment_iron_all_depths.jld2` | `NumericalOcean.bgc_dir[]/sediment_iron` |

The output is in `NumericalOcean.output_dir[]/pi_spinup/<PHASE>`.
