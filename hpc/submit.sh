#!/bin/bash
# Submits setup -> experiments array -> finalize, each starting only if the previous one
# succeeded. Run from the repo root:   bash hpc/submit.sh
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p hpc/logs experiments/results/hpc        # Slurm does not create the --output directory

setup=$(sbatch --parsable hpc/setup.slurm)
array=$(sbatch --parsable --dependency=afterok:"$setup" hpc/experiments.slurm)
final=$(sbatch --parsable --dependency=afterok:"$array" hpc/finalize.slurm)
echo "setup $setup -> experiments $array (tasks 0-17) -> finalize $final"
echo "monitor with: squeue -u $USER   |   logs in hpc/logs/"
