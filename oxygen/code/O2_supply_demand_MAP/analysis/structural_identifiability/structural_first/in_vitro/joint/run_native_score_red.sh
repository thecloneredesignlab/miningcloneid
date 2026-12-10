#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
set -euo pipefail

arm=${1:?Expected an analysis arm}
phase=${2:?Expected a phase}
study=${3:?Expected the study directory}
archive=${4:?Expected the production replay archive}
v7_root=${5:?Expected the V7 RED root}
results="$v7_root/results/synthetic_identifiability"
code="$study/code"
output="$study/$arm/$phase"
plan="$study/plans/${arm}_${phase}.tsv"

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

if [[ "$arm" == production ]]; then
    image=/share/lab_crd/taoli/Docker/o2_supply_demand_map_r442_hpc_exact.sif
    model="$archive/source/code/oxygen/code/O2_supply_demand_MAP/model"
    mkdir -p "$study/container_home" "$study/rcpp_cache"
    if [[ "$phase" == preflight || "$phase" == endpoint_preflight ]]; then
        printf '%s  %s\n' dfbd7ebe1209814ca25358e56ae4d5553c6dc19852f5567ce369ab23bebe3372 "$image" |
            sha256sum -c --status
        printf '%s  %s\n' 087417bf7d6e5d932aa6682e7e325b2445533b8fbc3e9a68cbc4bcb17a903ebb "$archive/source/seed144/fit_result.rds" |
            sha256sum -c --status
    elif [[ "$phase" == refit_scan || "$phase" == refit_replay ]]; then
        test -s "$study/refit_gate.tsv"
    elif [[ "$phase" == endpoint_* || "$phase" == refit_* ]]; then
        test -s "$study/preflight_gate.tsv"
    else
        test -f "$study/production/preflight/receipt.tsv"
    fi
    exec apptainer exec --cleanenv --home "$study/container_home" \
        --bind /share:/share --bind "$archive/source:$archive/source:ro" \
        --bind "$study/rcpp_cache:$model/.rcpp_cache_o2_supply_demand_map" \
        --env OPENBLAS_NUM_THREADS=1 --env OMP_NUM_THREADS=1 --env MKL_NUM_THREADS=1 \
        --env R_ENVIRON_USER=/dev/null --env R_PROFILE_USER=/dev/null \
        "$image" /usr/local/bin/o2-hpc-exact-rscript --vanilla "$code/native_score_production.R" \
        "$archive" "$results/20261125_joint_flow_conditional_01/inputs/parameters.tsv" "$phase" "$output" "$plan"
elif [[ "$arm" == v7 ]]; then
    exec "$v7_root/venv/bin/python" -B "$code/native_score_v7.py" \
        "$results/20261125_joint_flow_conditional_01" "$results/20261125_joint_flow_support_v7_01" \
        "$results/20261129_v7_one_parameter_refinement_01" "$phase" "$output" "$plan" "$study/v7/preflight"
else
    printf 'Unknown analysis arm\n' >&2
    exit 2
fi
