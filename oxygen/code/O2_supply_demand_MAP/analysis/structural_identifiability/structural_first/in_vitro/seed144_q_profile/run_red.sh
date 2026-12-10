#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
set -euo pipefail

study=${1:?Study directory required}
phase=${2:?Phase required}
shift 2
project=/share/lab_crd/taoli/Project/StructuralAndPracticalIdentifiability
archive=$project/oxygen/results/structural_identifiability/20261109_seed144_wp0
source=$archive/source
model=$source/code/oxygen/code/O2_supply_demand_MAP/model
prior=$project/oxygen/results/synthetic_identifiability/20261203_native_refit_sensitivity_01
image=/share/lab_crd/taoli/Docker/o2_supply_demand_map_r442_hpc_exact.sif

mkdir -p "$study/container_home" "$study/rcpp_cache"
if [[ "$phase" == preflight ]]; then
    printf '%s  %s\n' \
        dfbd7ebe1209814ca25358e56ae4d5553c6dc19852f5567ce369ab23bebe3372 "$image" \
        087417bf7d6e5d932aa6682e7e325b2445533b8fbc3e9a68cbc4bcb17a903ebb "$source/seed144/fit_result.rds" |
        sha256sum -c
else
    test -s "$study/preflight/receipt.tsv"
fi

exec apptainer exec --cleanenv --home "$study/container_home" --bind /share:/share \
    --bind "$source:$source:ro" \
    --bind "$study/rcpp_cache:$model/.rcpp_cache_o2_supply_demand_map" \
    --env OPENBLAS_NUM_THREADS=1 --env OMP_NUM_THREADS=1 --env MKL_NUM_THREADS=1 \
    --env R_ENVIRON_USER=/dev/null --env R_PROFILE_USER=/dev/null \
    "$image" /usr/local/bin/o2-hpc-exact-rscript --vanilla "$study/code/profile.R" \
    "$source" "$prior" "$study" "$phase" "${SLURM_ARRAY_TASK_ID:-1}" "$@"
