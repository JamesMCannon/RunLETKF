#!/bin/bash
# Step 3 of adopting L125K200: setup (instantiate and precompile into the job depot, check that MVIA holds
# L125K200, load test) -> (a) minimum pathset, 1x40 against 4x10 over 3 iterations, which must match
# exactly, results in m1/; (b) pair check of the G1 state with the new regions, results in
# pc/g1_state_t1_l125k200/. Lair: full nodes only, u7-23 excluded; small jobs on preemptable.
# Usage: bash optimize/submit_m1.sh            (M1_NTASKS pair-check tasks, default 120)
set -euo pipefail
PROJ=/projects/jaca8590/Julia/Optimize_LETKF/RunLETKF
LOGDIR=/scratch/alpine/jaca8590/Julia/Optimize_LETKF/logs
LAIR=(--qos=blanca-lair --exclude=bhpc-c5-u7-23 --nodes=1 --ntasks=1 --cpus-per-task=40 --mem=0 --parsable)
PRE=(--qos=preemptable --exclude=bhpc-c5-u7-23 --nodes=1 --ntasks=1 --parsable)
STATE=g1/state_t1
LABEL=g1_state_t1_l125k200
NTASKS=${M1_NTASKS:-120}
cd "$PROJ"

[ -e m1 ] && { echo "m1/ exists; move it aside first (runs refuse to overwrite or resume)"; exit 1; }
[ -e pc/$LABEL ] && { echo "pc/$LABEL exists; move it aside first (finished units would be skipped)"; exit 1; }
for f in g5.sh compare_g5.jl jobcommon.sh loadtest.jl PairCheck.jl paircheck.jl paircheck.sh paircheck_summary.jl; do
    [ -f optimize/$f ] || { echo "missing optimize/$f"; exit 1; }
done
[ -d $STATE/results ] || { echo "no $STATE/results"; exit 1; }

ENVSETUP='JULIA=/projects/jaca8590/software/julia-1.10.10/bin/julia
export JULIA_DEPOT_PATH=/projects/jaca8590/Julia/Julia_depot_runletkf/
export JULIA_CPU_TARGET="generic;skylake-avx512,clone_all;znver2,clone_all"
export JULIA_PKG_PRECOMPILE_AUTO=0
cd /projects/jaca8590/Julia/Optimize_LETKF/RunLETKF'

SETUP=$(sbatch "${LAIR[@]}" --job-name=letkf_m1_setup --time=04:00:00 --output="$LOGDIR/%x_%j.out" <<JOB
#!/bin/bash
set -euo pipefail
$ENVSETUP
export JULIA_NUM_PRECOMPILE_TASKS=\$SLURM_CPUS_PER_TASK
echo "== node \$(hostname), start \$(date -Is), JULIA_CPU_TARGET=\$JULIA_CPU_TARGET"
echo "RunLETKF \$(git rev-parse HEAD) (\$(git rev-parse --abbrev-ref HEAD))"
git status --porcelain
tr -d '\r' < Manifest.toml | awk '/^\[\[deps\.(LongwaveModePropagator|ModifiedVLFInversionAlgorithms|RootsAndPoles)\]\]/{p=\$0} p && /git-tree-sha1/{print p, \$0; p=""}'
"\$JULIA" --project=. -e '
    using Pkg
    isempty(Pkg.Registry.reachable_registries()) && Pkg.Registry.add("General")
    Pkg.instantiate()
    Pkg.precompile()
    using ModifiedVLFInversionAlgorithms
    const MVIA = ModifiedVLFInversionAlgorithms
    R = MVIA.avidregions()
    (length(R) == 10 && R[1].im == (-13.0, 0.0) && R[1].maxadaptivenodes == 1040 &&
        R[2].re == (41.5, 50.5) && R[2].im == (-7.5, -4.5) && R[2].maxadaptivenodes == 200) ||
        error("MVIA in the Manifest does not hold L125K200")
    MVIA.dmodal_finite() || error("LMP in the Manifest has the old dmodalequation")
    println("setup ok: L125K200, ", length(R), " regions")'
LT=\$(mktemp)
"\$JULIA" --project=. -t 4 optimize/loadtest.jl 2>&1 | tee "\$LT"
if grep -q -E "missing from the cache|does not support precompilation" "\$LT"; then
    echo "package caches are inconsistent; not starting the runs"; exit 1
fi
echo "== end \$(date -Is)"
JOB
)

MIN=$(sbatch --parsable --array=1-2 --job-name=letkf_m1 --time=06:00:00 \
    --export=ALL,G5_OUT=m1,G5_CFGS="min100_1x40 min100_4x10" \
    --dependency=afterok:$SETUP --kill-on-invalid-dep=yes --output="$LOGDIR/%x_%A_%a.out" optimize/g5.sh)
CHECK=$(sbatch "${PRE[@]}" --job-name=letkf_m1_check --cpus-per-task=1 --mem=16G --time=00:30:00 \
    --dependency=afterok:$MIN --kill-on-invalid-dep=yes --output="$LOGDIR/%x_%j.out" <<JOB
#!/bin/bash
set -euo pipefail
$ENVSETUP
{
"\$JULIA" --project=. optimize/compare_g5.jl m1/min100_4x10:m1/min100_1x40
echo "== root-polishing messages in the run logs (expected: none)"
grep -h -E "Unconverged root|guard90 of 90|Duplicate root dropped" $LOGDIR/letkf_m1_${MIN}_*.out | sort | uniq -c || echo "none"
} | tee m1/check.txt
JOB
)

LOAD=$(sbatch "${PRE[@]}" --job-name=pc_load_$LABEL --cpus-per-task=4 --mem=16G --time=00:30:00 \
    --dependency=afterok:$SETUP --kill-on-invalid-dep=yes --output="$LOGDIR/%x_%j.out" <<JOB
#!/bin/bash
set -uo pipefail
cd $PROJ
source optimize/jobcommon.sh
LT=\$(mktemp)
"\$JULIA" --project="\$PROJ" -t 4 optimize/loadtest.jl 2>&1 | tee "\$LT" || exit 1
if grep -q -E "missing from the cache|does not support precompilation" "\$LT"; then
    echo "package caches are inconsistent on this node; not starting the array"; exit 1
fi
JOB
)
ARR=$(sbatch --parsable --array=1-$NTASKS --job-name=pc_$LABEL \
    --export=ALL,PC_STATE=$STATE,PC_LABEL=$LABEL,PC_NTASKS=$NTASKS \
    --dependency=afterok:$LOAD --kill-on-invalid-dep=yes optimize/paircheck.sh)
SUM=$(sbatch "${PRE[@]}" --job-name=pc_sum_$LABEL --cpus-per-task=1 --mem=16G --time=00:30:00 \
    --dependency=afterany:$ARR --kill-on-invalid-dep=yes --output="$LOGDIR/%x_%j.out" <<JOB
#!/bin/bash
set -uo pipefail
cd $PROJ
source optimize/jobcommon.sh
PC_LABEL=$LABEL PC_EXPECTED=2200 "\$JULIA" --project="\$PROJ" optimize/paircheck_summary.jl | tee pc/$LABEL/summary.txt
JOB
)

echo "setup $SETUP"
echo "  -> exactness: minimum pathset $MIN (array 1-2, lair) -> check $CHECK; results m1/check.txt"
echo "  -> pair check: load test $LOAD -> array $ARR (1-$NTASKS, preemptable) -> summary $SUM; results pc/$LABEL/"
echo "logs in $LOGDIR"
