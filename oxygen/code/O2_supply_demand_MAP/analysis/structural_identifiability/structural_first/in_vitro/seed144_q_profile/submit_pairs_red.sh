#!/bin/bash
set -euo pipefail

study=${1:?Study directory required}
group=${2:?Profile group required}
point=${3:?Profile point required}
scenario=${4:?Simulation scenario required}
first=${5:?First replicate required}
last=${6:?Last replicate required}
role=${7:-bootstrap}
[[ "$group" == pilot || "$group" == remaining ]]
[[ "$role" == bootstrap || "$role" == coverage ]]
[[ "$scenario" =~ ^(independent|correlated|count_bridge|count_bridge_correlated)$ ]]
[[ "$point" =~ ^[1-9][0-9]*$ && "$first" =~ ^[1-9][0-9]*$ && "$last" =~ ^[1-9][0-9]*$ ]]
(( first <= last && last <= 799 ))
point_dir=$(printf 'point_%03d' "$point")
anchor="$study/anchors/$group/$point_dir/$scenario"
test -s "$anchor/design.rds"
test -s "$anchor/seeds.tsv"

receipt="$anchor/${role}_${first}_${last}.slurm"
if [[ -s "$receipt" ]]; then
    cat "$receipt"
    exit 0
fi
lock="${receipt}.lock"
mkdir "$lock"
trap 'rmdir "$lock"' EXIT

array=()
for ((replicate=first; replicate<=last; replicate++)); do
    draw=$(printf 'draw_%04d' "$replicate")
    if [[ ! -s "$study/$role/$group/$point_dir/$scenario/$draw/receipt.tsv" ]]; then
        array+=("$replicate")
    fi
done
if (( ${#array[@]} == 0 )); then
    printf 'Already collected\n'
    exit 0
fi
if (( ${#array[@]} == last - first + 1 )); then
    indices="$first-$last"
else
    indices=$(IFS=,; printf '%s' "${array[*]}")
fi

job=$(/cm/shared/apps/slurm/current/bin/sbatch --parsable --account=tao.li2 --partition=red \
    --qos=xxlarge --time=00:45:00 --array="$indices" --job-name="q_${role}_${group}_${point}" \
    --output="$study/logs/${role}_${group}_${point}_${scenario}.%A_%a.log" \
    "$study/code/run_red.sh" "$study" bootstrap_pair "$group" "$point" "$scenario" "$role")
printf '%s\n' "$job" | tee "$receipt"
