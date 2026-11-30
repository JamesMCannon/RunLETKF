#!/bin/bash
#SBATCH --job-name=letkf_h3
#SBATCH --qos=blanca-lair
#SBATCH --exclude=bhpc-c5-u7-19
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=0
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/alpine/jaca8590/Julia/Optimize_LETKF/logs/%x_%j.out

# H3 runs on one node, in order: each argument is <wave>:<config>. Configs: L1x40g40 (40 threads,
# --gcthreads=40), L4x10, L4x10g10 (workers --gcthreads=10), L8x5, L20x2, L40x1, M34 (one member: stages, allocations).
# 100 members of H1's state at t = 1, bench4 paths, one timed call. Results in h3/<wave>/<config>_<node>.
set -euo pipefail
[ $# -gt 0 ] || { echo "usage: h3.sh <wave>:<config> ..."; exit 1; }
source /projects/jaca8590/Julia/Optimize_LETKF/RunLETKF/optimize/jobcommon.sh
export H_STATE=h1/avid100_4x10 H_T=1 H_MEMBERS=100 H_CALLS=1 H_PATHSET=bench4
NODE=$(hostname -s)

LT=$(mktemp)
"$JULIA" --project="$PROJ" -t 4 optimize/loadtest.jl > "$LT" 2>&1 || { cat "$LT"; exit 1; }
if grep -q -E "missing from the cache|does not support precompilation" "$LT"; then
    cat "$LT"; echo "package caches are inconsistent on this node; not running"; exit 1
fi
echo "== load test ok"

for item in "$@"; do
    W=${item%%:*} CFG=${item#*:}
    out=h3/$W/${CFG}_$NODE
    case $CFG in
        L1x40g40) H_OUT=$out JFLAGS="--gcthreads=40" jl "$W $CFG" 40 optimize/harness.jl || echo "$CFG failed" ;;
        L4x10)    H_OUT=$out H_PROCS=4 H_PROC_THREADS=10 jl "$W $CFG" 1 optimize/harness.jl || echo "$CFG failed" ;;
        L4x10g10) H_OUT=$out H_PROCS=4 H_PROC_THREADS=10 H_PROC_FLAGS="--gcthreads=10" jl "$W $CFG" 1 optimize/harness.jl || echo "$CFG failed" ;;
        L8x5)     H_OUT=$out H_PROCS=8 H_PROC_THREADS=5 jl "$W $CFG" 1 optimize/harness.jl || echo "$CFG failed" ;;
        L20x2)    H_OUT=$out H_PROCS=20 H_PROC_THREADS=2 jl "$W $CFG" 1 optimize/harness.jl || echo "$CFG failed" ;;
        L40x1)    H_OUT=$out H_PROCS=40 H_PROC_THREADS=1 jl "$W $CFG" 1 optimize/harness.jl || echo "$CFG failed" ;;
        M34)
            S_MEMBER=1 S_OUT=h3/M3 jl M3 1 optimize/stages.jl || echo "M3 failed"
            S_MEMBER=1 A_PATHSET=warm A_RATE=0.001 A_OUT=h3/M4 jl M4 1 optimize/allocs.jl || echo "M4 failed" ;;
        *) echo "unknown config $CFG"; exit 1 ;;
    esac
done
echo "== node $NODE done $(date -Is)"
