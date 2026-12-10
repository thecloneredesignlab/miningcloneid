#!/bin/bash -l
#SBATCH --job-name=v7-culture-support
#SBATCH --qos=xxlarge
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=12:00:00
#SBATCH --requeue
#SBATCH --signal=B:USR1@600
set -euo pipefail

root=${1:?Expected the staged handoff directory}
batch=${2:?Expected the final local batch number}
code=${3:-"$root/code"}
results="$root/results"
source="$results/synthetic_identifiability/20261125_joint_flow_conditional_01"
run="$results/synthetic_identifiability/20261125_joint_flow_support_v7_01"
html="$results/invitro_passage_structural_identifiability_v7.html"
python="$root/venv/bin/python"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

id -un
hostname
if [[ ! -f "$source/build/culture.dylib" ]]; then
    bash "$code/run.sh" build "$source"
fi
"$python" -B "$code/hpc_support.py" "$source" "$run" \
    "$root/logs/checkpoint_replay_${SLURM_JOB_ID}_${SLURM_RESTART_COUNT:-0}.tsv" --check-batch "$batch"

controller=
request_checkpoint() {
    if [[ -n "$controller" ]]; then
        kill -USR1 "$controller" 2>/dev/null || true
    fi
}
trap request_checkpoint USR1
"$python" -B "$code/hpc_support.py" "$source" "$run" "$html" &
controller=$!
set +e
while true; do
    wait "$controller"
    status=$?
    if ! kill -0 "$controller" 2>/dev/null; then
        break
    fi
done
set -e
if [[ "$status" == 75 ]]; then
    exec scontrol requeue "$SLURM_JOB_ID"
fi
exit "$status"
