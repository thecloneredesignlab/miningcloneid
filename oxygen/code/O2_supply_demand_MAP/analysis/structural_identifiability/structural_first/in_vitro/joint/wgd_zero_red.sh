#!/bin/bash -l
# Submit each frozen draw as one single-threaded task and collect each complete look.
set -euo pipefail

run=$1
root=$2
action=$3
first=$4
last=$5
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
cd "$run"
script="$run/code/wgd_zero_red.sh"
source="$root/results/synthetic_identifiability/20261125_joint_flow_conditional_01"
archive="$root/results/synthetic_identifiability/20261125_joint_flow_support_v7_01"
# RED rejects the partition default because it exceeds the xxlarge QoS maximum.
sched=(--parsable --partition=red --qos=xxlarge -A tao.li2 --time=12:00:00 --cpus-per-task=1 --mem=2G)

python_run() {
    local command=$1
    shift
    "$root/venv/bin/python" -B code/wgd_zero.py "$command" "$source" "$archive" "$run" "$@"
}

collect_after() {
    local target=$1 phase=$2 predecessor=$3 job
    job=$(sbatch "${sched[@]}" --dependency="afterany:$predecessor" --job-name="v7-wgd-review-$target" \
        --output="$run/logs/review-$target-%j.log" "$script" "$run" "$root" collect "$phase" "$target")
    printf '%s\t%s\t%s\t%s\n' "$target" "$phase" "$predecessor" "${job%%;*}" >> collect_jobs.tsv
}

submit_array() {
    local phase=$1 array=$2 target=$3 id
    id=$(sbatch "${sched[@]}" --array="$array" --job-name="v7-wgd-$phase-$target" \
        --output="$run/logs/$phase-$target-%A_%a.log" "$script" "$run" "$root" "$phase" NA "$target")
    id=${id%%;*}
    printf '%s\t%s\t%s\t%s\n' "$target" "$phase" "$array" "$id" >> array_jobs.tsv
    if [[ $phase == recover ]]; then
        collect_after "$target" after_recovery "$id"
    else
        collect_after "$target" initial "$id"
    fi
}

case "$action" in
    pair|recover)
        python_run "$action" --index "${SLURM_ARRAY_TASK_ID:?Expected a Slurm array task}"
        ;;
    start)
        test -s design.tsv
        test -s kernel_check.tsv
        test ! -e array_jobs.tsv
        "$root/venv/bin/python" -B code/wgd_zero_figure.py "$run"
        printf 'target\tphase\tarray\tjob_id\n' > array_jobs.tsv
        printf 'target\tlabel\tpredecessor\tjob_id\n' > collect_jobs.tsv
        submit_array pair "$first-$last" "$last"
        ;;
    collect)
        python_run collect --index "$last" --label "$first"
        look="look_${last}_${first}.tsv"
        decision=$(awk -F '\t' 'NR==2{print $NF}' "$look")
        can_recover=$(awk -F '\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="recovery_could_decide") j=i} NR==2{print $j}' "$look")
        if [[ $decision != inconclusive || $last == 6399 && ( $can_recover != True || -e recovery_admitted.tsv ) ]]; then
            cp "$look" final_decision.tmp
            mv final_decision.tmp final_decision.tsv
            "$root/venv/bin/python" -B code/wgd_zero_figure.py "$run"
        elif [[ $can_recover == True && ! -e recovery_admitted.tsv ]]; then
            candidates="recovery_candidates_${last}_${first}.tsv"
            test -s "$candidates"
            array=$(awk 'NR>1' "$candidates" | paste -sd, -)
            printf 'look\treplicates\n%s\t%s\n' "$last" "$array" > recovery_admitted.tsv
            submit_array recover "$array" "$last"
        elif [[ $last == 199 ]]; then
            submit_array pair 200-1599 1599
        elif [[ $last == 1599 ]]; then
            submit_array pair 1600-6399 6399
        else
            exit 2
        fi
        ;;
    *)
        exit 2
        ;;
esac
