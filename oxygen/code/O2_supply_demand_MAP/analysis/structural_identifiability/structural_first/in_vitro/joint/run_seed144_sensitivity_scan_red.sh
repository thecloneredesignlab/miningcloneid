#!/bin/bash
#SBATCH --job-name=v7-seed144-scan
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
set -euo pipefail

root=${1:?Expected the RED V7 root}
stage=${2:?Expected the staged scan directory}
output=${3:?Expected the comparison results directory}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

exec "$root/venv/bin/python" -B "$stage/seed144_sensitivity_scan.py" \
    "$root/results/synthetic_identifiability/20261125_joint_flow_conditional_01" \
    "$output/preflight" "$output/scan"
