#!/bin/bash
#SBATCH --job-name=oaemip-pi-spinup
#SBATCH --gpus=1
#SBATCH --time=3-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=16G
#SBATCH --output=%x-%j.out

# Add your cluster's account and partition, and load Julia as it does, before the last line. The job stops itself on a
# checkpoint after 70 hours, which has to be less than the time asked for above.

# The preindustrial spin-up (examples/preindustrial_spinup/preindustrial_spinup.jl), a phase at a time. A job carries
# on from the latest checkpoint in its phase's directory, so submit a phase's line again until it has run its cycles.
# From this repository's root:
#
#   PHASE=tuned sbatch examples/preindustrial_spinup/preindustrial_spinup.sbatch
#       10 cycles of JRA55-do 1958--1968 (110 years), the burial tuned to the rivers
#   PHASE=fixed sbatch examples/preindustrial_spinup/preindustrial_spinup.sbatch
#       3 cycles from the tuned phase's last checkpoint, the burial fixed: the state the historical run starts from

echo "PHASE=${PHASE:-unset} on $(hostname)"
nvidia-smi --query-gpu=name,driver_version --format=csv

julia --project --threads=4 --gcthreads=4,1 examples/preindustrial_spinup/preindustrial_spinup.jl
