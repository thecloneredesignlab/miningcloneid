#!/bin/bash
#SBATCH --job-name=v7-sensitivity-refine
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
set -euo pipefail

root=${1:?Expected the RED V7 root}
code=${2:?Expected the staged code directory}
previous=${3:?Expected the original sensitivity result directory}
output=${4:?Expected a new refinement result directory}
results="$root/results/synthetic_identifiability"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

exec "$root/venv/bin/python" -B "$code/prediction_sensitivity_refine.py" \
    "$results/20261125_joint_flow_conditional_01" \
    "$results/20261125_joint_flow_support_v7_01" "$previous" "$output"
