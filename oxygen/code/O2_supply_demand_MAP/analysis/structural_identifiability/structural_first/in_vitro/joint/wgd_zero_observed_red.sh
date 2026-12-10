#!/bin/bash -l
# Validate the archived design and fit the two observed-data arms on RED.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

run=$1
root=$2
cd "$run"
g++ -std=c++17 -O2 code/wgd_zero_kernel_test.cpp -o kernel_test
./kernel_test > kernel_check.tsv
exec "$root/venv/bin/python" -B code/wgd_zero.py prepare \
    "$root/results/synthetic_identifiability/20261125_joint_flow_conditional_01" \
    "$root/results/synthetic_identifiability/20261125_joint_flow_support_v7_01" "$run"
