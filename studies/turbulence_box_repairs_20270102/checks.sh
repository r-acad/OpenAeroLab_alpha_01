#!/bin/bash
# checks.sh <tree under TEMP_DELETEABLE, or main> <folder under results> <what ...>: runs the box's programs on that tree, one Julia process with one thread at a time. what: uniform shear vortex (T8), small (T9), long1 long2 (T4, two sets of random numbers), bad (T6)
ROOT=<workspace>; PRIV=$ROOT/02_PRIVATE_PROJECT_DEVELOPMENT; V=$PRIV/validation/turbulence_box_repairs_20270102
[ "$1" = main ] && SRC=$ROOT/01_PUBLIC_PROJECT_REPOSITORY || SRC=$PRIV/TEMP_DELETEABLE/$1; OUT=$V/results/$2; shift 2; mkdir -p "$OUT"; cd "$OUT"
export CUDA_VISIBLE_DEVICES=-1 OPENBLAS_NUM_THREADS=1; B=$(cygpath -m $SRC/solvers/turbulence_box); J="nice -n 10 julia --startup-file=no --threads=1 --project=$(cygpath -m $SRC/solvers/pbcav_s1030/src/pbcav)"
one() { n=$1; f=$2; shift 2; $J "$B/$f" "$@" > "$n.log" 2>&1; rc=$?; echo "$(date +%T) $n exit $rc: $(grep -v '^ *\[\|^Stacktrace\|^ *@\|^in expr\|^$' "$n.log" | grep "ERROR\|MET\|MISSED\|ended" | tail -1 | cut -c1-330)" | tee -a done.txt; }
echo "$(date '+%F %T') Madrid checks.sh on $SRC: $* (MSYS $$, 1 thread)" >> $V/pids.txt
for w in "$@"; do case $w in
  uniform|shear|vortex) one $w checks/test_patch.jl $w;;
  small) one small hump.jl small device=cpu m=100 x0=-0.2 x1=1.5 span=0.06 units=1 block=0.5 every=5 slim=0.02 soft=1 eddies=0;;
  long1) one long1 hump.jl long1 device=cpu m=40 units=4 block=1 every=5;;
  long2) one long2 hump.jl long2 device=cpu m=40 units=4 block=1 every=5 seed=2;;
  bad) for a in "units=1" "units=3" "geo=humb" "law=true" "eddies=yes" "units=5 law=1" "device=crad" "sgs=smagorinsky" "fine=0.35:1.25" "m=forty" "every=2.5" "unit=1" "span"; do one "bad $a" hump.jl bad m=40 $a; done
       one "bad channel wall" channel.jl bad H=10 wall=nonsense; one "bad channel no reference" channel.jl bad H=10; one "blows up" hump.jl blow device=cpu m=40 units=0.5 block=0.5 every=5 U=0.45;;
esac; done
