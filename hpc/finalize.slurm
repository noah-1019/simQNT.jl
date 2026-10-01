#!/bin/bash
#SBATCH --job-name=simqnt_finalize                   # the name of your job
#SBATCH --output=/scratch/njp257/simQNT.jl/hpc/logs/%x_%j.txt   # output and errors (%j = job id)
#SBATCH --chdir=/scratch/njp257/simQNT.jl            # repo root

# Merges experiments/results/hpc/scaling_*.csv into experiments/results/scaling.csv and draws
# every figure (plot_all). Reading CSVs and plotting only: a few minutes, mostly CairoMakie's
# first-call compilation.
#SBATCH --time=30                                    # minutes
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --mail-type=FAIL,END                         # email notification if it fails / finishes

srun date
module load julia
julia --version

srun julia --project=experiments hpc/finalize.jl

srun date
