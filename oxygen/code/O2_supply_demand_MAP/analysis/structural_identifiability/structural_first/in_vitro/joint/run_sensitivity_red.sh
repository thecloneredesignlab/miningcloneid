#!/bin/bash
#SBATCH --job-name=v7-one-parameter
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
set -euo pipefail

root=${1:?Expected the RED V7 root}
code=${2:?Expected the staged sensitivity code directory}
output=${3:?Expected a new result directory}
prior=${4:-0}
results="$root/results/synthetic_identifiability"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

exec "$root/venv/bin/python" -B "$code/prediction_sensitivity.py" \
    "$results/20261125_joint_flow_conditional_01" \
    "$results/20261125_joint_flow_support_v7_01" "$output" --max-evaluations 2000 --prior-evaluations "$prior"
