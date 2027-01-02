# How to run it again

The test is part of the solver: `solvers/hydrofoil/checks/test_time.jl`. It takes a saved flow with vapour, marches it over the same short time with 4, 8 and 16 steps by each scheme, and prints the errors and orders.

The flow must be moving: from a steady flow nothing changes and there is no error to measure. The flow of 25 November was a cavity in motion and is not in the repository. Any other will do:

1. Make a flow with a vapour sheet with `setup/run.sh` of [the sheets on the thinner NACA 66](../../../hydrofoil_and_cavitation/naca66mod_9pc_sheet/README.md), here called `sheet`.
2. Set it in motion by a sudden small change of pressure, and keep it after 20 steps:

```
julia --startup-file=no --threads=4 --project=src solvers/hydrofoil/run_case.jl moving usemesh=1 start=sheet sigma=<0.05 lower> alpha=4 re=2.05e6 order=2 comp_bound=1e30 mix_first=0.5 upw_smooth=0.05 upw_scalar=0.005 src_smooth=0.02 sst_guard=2 trust=mix tupdate=log tlim=3 timestep=global cfl=0.01 growth=1 cflmax=0.01 cflmin=1e-6 cflramp=1 tscale=4 steps=20 tol=0
```

3. Test it:

```
julia --startup-file=no --threads=4 --project=src solvers/hydrofoil/checks/test_time.jl moving T=0.04 n=4
```

This recipe has not been tried in this form. The marches of 25 November took 59 minutes, the reference among them 22.
