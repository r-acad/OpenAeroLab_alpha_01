#!/usr/bin/env bash
# Private software checks and read-only measurements. One log per invocation.
set -eo pipefail
D=$(cd "$(dirname "$0")" && pwd)
cd "$D/../.."
C=validation/cav_newton_20261122
J=apps/airfoil_web
P=validation/section_evidence
R=../01_PUBLIC_PROJECT_REPOSITORY
[ "$(cd "$P" && pwd)" = "$D" ]
job=$1; shift
[[ "$job" =~ ^[a-z0-9_]+$ ]] && [ ! -e "$D/$job.out" ] || exit 1
export TEMP="$(cygpath -aw "$PWD/TEMP_DELETEABLE")" TMPDIR="$PWD/TEMP_DELETEABLE"
export TMP="$TEMP" OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export LUDWIG_PRIVATE_ROOT="$(cygpath -aw "$PWD")" AIRFOIL_WEB_NO_BROWSER=1 LUDWIG_WEB_NO_BROWSER=1
source validation/linear_solver_20261124/wl1_gate.sh
source "$LSDIR/review/launch_gate/shared_gate.sh"
trap wl_shared_drop EXIT
record(){ echo "$(date '+%F %T Madrid') $job $*"|tee -a "$D/pids.txt"; }
record "bash MSYS $$ Windows $(cat /proc/$$/winpid)"
export WL1_POLL_SECONDS=12
threads=1
if [ "$1" = pressure ];then threads=4; fi
wl_shared_reserve $((threads+2)) 8
project="$R/third_party/JXfoil"
if [ "$1" = pressure ];then
    shift
    project="$R/solvers/pbcav_s1030/src/pbcav"
    export JULIA_NUM_THREADS="$threads"
    if env | grep -Eq '^(PB_|TEM_|TOPO_|CAV_MOVIE_|AIRFOIL_LOWSPEED_)'; then exit 2; fi
fi
if [ "$1" = cav ]; then shift; project="$R/src"; fi
if [ "$1" = parse ]; then shift; set -- validation/ks_paper_20261114/jxfoil_dual/parsecheck2.jl "$@"; fi
set -o noclobber
julia --startup-file=no --threads="$threads" --project="$project" "$@" > "$D/$job.out" 2>&1 &
j=$!
record "julia MSYS $j Windows $(cat /proc/$j/winpid) threads $threads OPENBLAS 1"
wl_shared_visible "$j"
rc=0
wait "$j" || rc=$?
record "ENDED exit $rc"
exit "$rc"
