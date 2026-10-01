#!/bin/bash
#SBATCH --job-name=simqnt_v04                        # the name of your job
#SBATCH --output=/scratch/njp257/simQNT.jl/hpc/logs/%x_%A_%a.txt   # output and errors (%A = job id, %a = task)
#SBATCH --chdir=/scratch/njp257/simQNT.jl            # repo root: everything runs with --project=experiments
#SBATCH --array=0-17                                 # 0: Exp 0 + Exp 4 check, 1-16: one (family, noise) line each, 17: validation

# One single-threaded Julia process per task; independent array tasks scale linearly.
#
# Sizing (measured on Apple silicon, one thread, Pauli-frame simulation backend): a cell takes
# 0.1-1 s at N <= 32 and up to ~3 s at N = 64 (a D cell: 94 repetitions x 20,000 shots, now
# dominated by the MLE fits, not the simulation); design solves take <= 31 s (random dense,
# N = 64). A line has <= 160 cells, so even the heaviest task should finish in ~15-30 min;
# task 17 (validation, incl. SDP cross-checks and BigFloat inverses) in ~15 min. 2 h is ~4x
# headroom for a slower core plus first-call compilation. Tasks are resumable: if one hits the
# limit, resubmit just that index, e.g. `sbatch --array=7 hpc/experiments.slurm`.
#SBATCH --time=2:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --mail-type=FAIL,END                         # email notification if it fails / finishes

srun date
echo "SLURM_ARRAY_TASK_ID=$SLURM_ARRAY_TASK_ID  SLURM_CPUS_ON_NODE=$SLURM_CPUS_ON_NODE"

module load julia
julia --version

srun --cpu-bind=cores julia --project=experiments -t 1 --heap-size-hint=3G \
    hpc/run_task.jl "$SLURM_ARRAY_TASK_ID"

srun date
