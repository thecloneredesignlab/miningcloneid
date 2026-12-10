#!/bin/bash
#SBATCH --job-name=v7-bracket-review
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
set -euo pipefail

root=${1:?Expected the RED V7 root}
code=${2:?Expected the staged review code directory}
previous=${3:?Expected the sealed stage-two result directory}
output=${4:?Expected an independent review output directory}
results="$root/results/synthetic_identifiability"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

exec "$root/venv/bin/python" -B "$code/support_priority_recovery_stage3.py" \
    "$results/20261125_joint_flow_conditional_01" \
    "$results/20261125_joint_flow_support_v7_01" "$previous" "$output"
