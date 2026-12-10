#!/bin/bash
#SBATCH --job-name=V6-wgd-observed
#SBATCH --qos=xlarge
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --time=04:00:00
#SBATCH --array=1-2
#SBATCH --no-requeue
set -eu
: "${V6_ROOT:?Set the approved RED V6 handoff}" "${WGD_ADAPTER:?Set the frozen adapter path}"
source "$V6_ROOT/ops/runtime.sh"
cd "$V6_PROFILE_CODE"
export PYTHONPATH="$V6_PROFILE_CODE:$PYTHONPATH"
exec "$PYTHON" -Bu "$WGD_ADAPTER" observed --slot "$SLURM_ARRAY_TASK_ID"
