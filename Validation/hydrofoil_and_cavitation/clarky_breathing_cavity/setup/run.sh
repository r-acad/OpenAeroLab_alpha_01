#!/bin/bash
# Clark-Y 11.7 % with a cavity that breathes, in physical time, with the public hydrofoil solver, from the repository's folder.
# First the steady sheets of Validation/hydrofoil_and_cavitation/clarky_cavity_length/setup/run.sh. Then the cavitation number is moved on to the tunnel's point and the flow marched in time.
# One chord time is 100 steps, about 1 to 2 hours on four processor cores. One cycle takes 8 to 9 chord times.
S=solvers/hydrofoil; J='julia --startup-file=no --threads=4 --project=src'
march() { # name, angle, Reynolds number, start, cavitation number at the outlet, number of steps
  $J $S/run_case.jl $1 usemesh=1 alpha=$2 re=$3 start=$4 sigma=$5 steps=$6 order=2 comp_bound=1e30 mix_first=0.5 upw_smooth=0.05 upw_scalar=0.005 src_smooth=0.02 trust=mix sst_guard=2 tupdate=log tlim=3 wdiag=1 abound=1 \
    timestep=global cfl=0.01 growth=1.5 cflmax=0.01 cflmin=1e-6 cflramp=1 tscale=4 tol=0 tscheme=bdf2 tcorr=1 tutol=5e-3 tnewton=2 floorstop=5 snap=0.2 sigstep=0.001 prate=1 rfloor=0.01 tdamp=3
}
march cy4t 4 6.5e5 cy4_1.18 1.103 1300
march cy10t 10 4.7e5 cy10_2.22 1.960 2500
march cy12t 12 4.7e5 cy12_2.45 2.215 2800
