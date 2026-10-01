#!/bin/bash
#SBATCH --job-name=simqnt_setup                      # the name of your job
#SBATCH --output=/scratch/njp257/simQNT.jl/hpc/logs/%x_%j.txt   # output and errors (%j = job id)
#SBATCH --chdir=/scratch/njp257/simQNT.jl            # repo root: everything runs with --project=experiments

# Installs and precompiles the package and the experiments environment once, so the 18 array
# tasks do not all precompile the same depot at the same time. Precompiling simQNT's stack
# (QuantumSavory, JuMP, Clarabel, CairoMakie, ...) takes 10-30 min on a first run.
#SBATCH --time=60                                    # minutes
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4                            # precompilation runs in parallel
#SBATCH --mail-type=FAIL                             # email notification if it fails

srun date
echo "SLURM_CPUS_ON_NODE=$SLURM_CPUS_ON_NODE"

# The Manifests were resolved with Julia 1.12; check `module avail julia` for this cluster's exact name.
module load julia
julia --version

export JULIA_NUM_PRECOMPILE_TASKS=$SLURM_CPUS_PER_TASK
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
julia --project=experiments -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'

srun date
