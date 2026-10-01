#!/bin/bash
#SBATCH --job-name=simqnt_v04                        # the name of your job
#SBATCH --output=/scratch/njp257/simQNT.jl/hpc/logs/%x_%A_%a.txt   # output and errors (%A = job id, %a = task)
#SBATCH --chdir=/scratch/njp257/simQNT.jl            # repo root: everything runs with --project=experiments
#SBATCH --array=0-17                                 # 0: Exp 0 + Exp 4 check, 1-16: one (family, noise) line each, 17: validation

# One single-threaded Julia process per task. Threads do not help this workload: `simulate`
# allocates ~15 KB per shot, so threads mostly wait on the stop-the-world GC (measured: 1.3x at
# 5 threads). Independent array tasks scale linearly instead. The second CPU serves the
# second parallel GC marking thread (--gcthreads=2).
#
# Sizing (measured on Apple silicon, one thread): a cell takes 1-10 s at N <= 32 and ~27 s for a
# D cell at N = 64 (94 repetitions x 20,000 shots); design solves take <= 31 s. The star lines
# took ~10 min each, and the longest (path / tree depolarizing, long Euler walks) are estimated
# at 1-2 h. A cluster core may be ~2x slower, so 8 h is ~3-4x headroom. Every task is
# resumable: if one hits the limit, resubmit just that index, e.g. `sbatch --array=7 hpc/experiments.slurm`.
# Peak resident memory was ~3 GB with --heap-size-hint=4G; 8 GB leaves room for the GC.
#SBATCH --time=8:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --mail-type=FAIL,END                         # email notification if it fails / finishes

srun date
echo "SLURM_ARRAY_TASK_ID=$SLURM_ARRAY_TASK_ID  SLURM_CPUS_ON_NODE=$SLURM_CPUS_ON_NODE"

module load julia
julia --version

srun --cpu-bind=cores julia --project=experiments -t 1 --gcthreads=2 --heap-size-hint=4G \
    hpc/run_task.jl "$SLURM_ARRAY_TASK_ID"

srun date
