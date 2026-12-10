#!/bin/bash
#SBATCH --job-name=v7-seed144-preflight
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
set -euo pipefail

root=${1:?Expected the RED V7 root}
stage=${2:?Expected the staged preflight directory}
output=${3:?Expected a new preflight output directory}
results="$root/results/synthetic_identifiability"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

exec "$root/venv/bin/python" -B "$stage/seed144_sensitivity_preflight.py" \
    "$results/20261125_joint_flow_conditional_01" \
    "$results/20261125_joint_flow_support_v7_01" \
    "$results/20261129_v7_one_parameter_refinement_01" \
    "$stage/seed144_mechanisms.tsv" "$output"
