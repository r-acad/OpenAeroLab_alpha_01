#!/bin/bash
# chain_au.sh: the SIMPLEC factor on Fine, eight steps from the stored late and early states (the first variant is a warm-up)
cd "$(dirname "$0")"; T=$(cygpath -m "$PWD/../../TEMP_DELETEABLE/scaling"); I=$PWD/inputs
w(){ while [ -d ../../TEMP_DELETEABLE/GPU_LOCK.d ]; do sleep 5; done; sleep "${1:-90}"; }
w 45; FROM=$T/flap_level2_step125.jls STEPS=8 bash launch.sh aufine_late recycle_runs.jl $I/flap_a4.toml $I/naca4412_base.dat 2 4 "au=0.96,au=0.95,au=0.97,au=0.98,au=0.985,au=0.99,au=0.995" 60
w 45; FROM=$T/flap_level2_step30.jls STEPS=8 bash launch.sh aufine_early recycle_runs.jl $I/flap_a4.toml $I/naca4412_base.dat 2 4 "au=0.96,au=0.95,au=0.97,au=0.98,au=0.99" 60
