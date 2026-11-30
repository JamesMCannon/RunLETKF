#!/bin/bash
# H3 submission. Each node job runs its configurations in order (optimize/h3.sh), pinned to a node so a
# later wave can put a layout on a different node. Lair, full nodes, u7-19 excluded.
#   bash optimize/submit_h3.sh          waves 1 and 2 on u7-20 to u7-23, M3/M4 after wave 2 on u7-20
#   bash optimize/submit_h3.sh wave3    second runs of 1×40, 8×5 and 20×2, each on a different node from
#                                       its wave-1 run, plus a third plain 4×10
#   bash optimize/submit_h3.sh 40x1     one 40×1 run on whichever lair node frees first (u7-19 excluded)
# Each submission ends with h3/analysis.txt (optimize/compare_h3.jl over every run so far).
set -euo pipefail
PROJ=/projects/jaca8590/Julia/Optimize_LETKF/RunLETKF
LOGDIR=/scratch/alpine/jaca8590/Julia/Optimize_LETKF/logs
N=bhpc-c5-u7
cd "$PROJ"

for f in h3.sh harness.jl stages.jl allocs.jl compare_h3.jl jobcommon.sh loadtest.jl; do
    [ -f optimize/$f ] || { echo "missing optimize/$f"; exit 1; }
done
[ -d h1/avid100_4x10/results ] || { echo "no h1/avid100_4x10/results"; exit 1; }

case ${1:-waves12} in
    waves12)
        [ -e h3 ] && { echo "h3/ exists; move it aside first (the harness refuses to overwrite)"; exit 1; }
        PLAN=("$N-20 w1:L1x40g40 w2:L4x10 m:M34"
              "$N-21 w1:L4x10 w2:L4x10g10"
              "$N-22 w1:L8x5 w2:L4x10g10"
              "$N-23 w1:L20x2 w2:L4x10g10") ;;
    wave3)
        [ -d h3/w1 ] || { echo "no h3/w1: run waves 1 and 2 first"; exit 1; }
        [ -e h3/w3 ] && { echo "h3/w3 exists"; exit 1; }
        PLAN=("$N-21 w3:L1x40g40"
              "$N-23 w3:L8x5"
              "$N-20 w3:L20x2"
              "$N-22 w3:L4x10") ;;
    40x1)
        [ -d h3/w1 ] || { echo "no h3/w1: run waves 1 and 2 first"; exit 1; }
        [ -e h3/w4 ] && { echo "h3/w4 exists"; exit 1; }
        PLAN=("any w4:L40x1") ;;
    *) echo "usage: submit_h3.sh [wave3 | 40x1]"; exit 1 ;;
esac

ids=()
for entry in "${PLAN[@]}"; do
    read -r node items <<< "$entry"
    where=(); [ "$node" = any ] || where=(--nodelist=$node)
    id=$(command sbatch --parsable ${where[@]+"${where[@]}"} --export=ALL optimize/h3.sh $items)
    echo "$node: $items -> job $id"
    ids+=($id)
done
dep=$(IFS=:; echo "${ids[*]}")
A=$(command sbatch --parsable --qos=preemptable --exclude=bhpc-c5-u7-19 --nodes=1 --ntasks=1 --cpus-per-task=1 \
    --mem=16G --time=00:30:00 --job-name=letkf_h3_analysis --dependency=afterany:$dep \
    --output="$LOGDIR/%x_%j.out" --export=ALL <<JOB
#!/bin/bash
set -euo pipefail
cd $PROJ
source optimize/jobcommon.sh
"\$JULIA" --project="\$PROJ" optimize/compare_h3.jl | tee h3/analysis.txt
JOB
)
echo "analysis $A (after $dep): h3/analysis.txt; logs in $LOGDIR/letkf_h3_<job>.out"
