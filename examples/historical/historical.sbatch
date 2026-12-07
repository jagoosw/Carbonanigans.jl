#!/bin/bash
#SBATCH --job-name=oaemip-historical
#SBATCH --gpus=1
#SBATCH --time=3-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=16G
#SBATCH --output=%x-%j.out

# Add your cluster's account and partition, and load Julia as it does, before the last line. The job stops itself on a
# checkpoint after 70 hours, which has to be less than the time asked for above.

# The historical run (examples/historical/historical.jl), a stage at a time. Each job stops itself on a checkpoint after
# 70 hours and the next carries on from the latest checkpoint in the stage's directory, so submit a stage's line again
# until its log ends with "Stage ... is complete"; then the next stage's, which starts from the checkpoint that one
# wrote at its stop time (and refuses to start without it). From this repository's root:
#
#   STAGE=industrial sbatch examples/historical/historical.sbatch
#       14 loops of JRA55-do 1958--1968 from 1 July 1804, the physics reset every loop, two carbonate systems (the
#       historical CO₂ and 284.32 ppm), from the latest checkpoint at a reset of the spin-up's fixed phase
#       (examples/preindustrial_spinup) and its burial_parameters.jld2
#   and the main run's other stages, two carbonate systems throughout:
#   STAGE=jra    6 July 1958 to 1 January 2020, JRA55-do at its dates, with a checkpoint at the end of every year
#   STAGE=era5   to 1 January 2026, ERA5 corrected onto JRA55-do
#
#   The branches, six carbonate systems each (a control and the year's five releases), which can run at the same time
#   as each other and as the main run once jra has written the checkpoint they start from:
#   STAGE=oae97  from jra's checkpoint of 31 December 1996 to 1 January 2020      then STAGE=oae97_era5 to 1 January 2026
#   STAGE=oae99  from jra's checkpoint of 31 December 1998 to 1 January 2020      then STAGE=oae99_era5
#   STAGE=oae03  from jra's checkpoint of 31 December 2002 to 1 January 2020      then STAGE=oae03_era5
#
#   The ERA5 stages need CDSAPI in the environment (historical_era5.jl)

echo "STAGE=${STAGE:-unset} on $(hostname)"
nvidia-smi --query-gpu=name,driver_version --format=csv

julia --project --threads=4 --gcthreads=4,1 examples/historical/historical.jl
