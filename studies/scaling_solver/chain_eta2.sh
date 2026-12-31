#!/bin/bash
# chain_eta2.sh: is the relative goal's gain on the small mesh real? The flapped section at three more angles, from nothing
cd "$(dirname "$0")"; I=$PWD/inputs
w(){ while [ -d ../../TEMP_DELETEABLE/GPU_LOCK.d ]; do sleep 3; done; sleep "${1:-35}"; }
for a in 0 8 10; do w; bash launch.sh eta_0_a$a factor_runs.jl $I/flap_a4.toml $I/naca4412_base.dat 0 $a "au=0.94,au=0.94;eta=1e-5,au=0.94;eta=1e-6" 90; done
