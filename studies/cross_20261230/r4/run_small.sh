#!/bin/bash
# bash run_small.sh [drop] [threads]: the small case (rules J1 to J4)
R=<workspace>; T=$R/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE; C=$(cygpath -m $T/r4/solver)
export FOIL=$C/../naca0012.dat OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@;$(cygpath -m $R/01_PUBLIC_PROJECT_REPOSITORY/third_party/JXfoil);@stdlib"
cp $T/tr6/solvers/pbcav_s1030/tools/naca0012_tmr_sharp_app1201.dat $T/r4/naca0012.dat
cd $(dirname "$0") && exec julia --startup-file=no --threads=${2:-4} --project=$C/src/pbcav ${SCRIPT:-small.jl} $C ${1:-1}
