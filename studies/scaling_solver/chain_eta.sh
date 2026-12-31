#!/bin/bash
# chain_eta.sh: the relative goal of the coupled solve in whole runs: the small mesh from nothing, then Standard with its own start
cd "$(dirname "$0")"; I=$PWD/inputs
w(){ while [ -d ../../TEMP_DELETEABLE/GPU_LOCK.d ]; do sleep 3; done; sleep "${1:-35}"; }
w; bash launch.sh eta_0 factor_runs.jl $I/flap_a4.toml $I/naca4412_base.dat 0 4 "au=0.94,au=0.94;eta=1e-5,au=0.94;eta=1e-6,au=0.94;eta=3e-5,au=0.94;eta=1e-7" 90
w; bash launch.sh eta_1 factor_runs.jl $I/flap_a4.toml $I/naca4412_base.dat 1 4 "full=1;au=0.95,full=1;au=0.97;eta=1e-5,full=1;au=0.97;eta=1e-6" 200
