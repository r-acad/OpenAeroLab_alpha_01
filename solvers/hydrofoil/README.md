# Hydrofoil solver

Computes the flow of water past a hydrofoil section, with or without vapour on it, and improves the section.

- **Equations:** water and vapour as one mixture that can be compressed (density, velocity, share of vapour), with a turbulence model (`turb=sst`, the default, or `turb=sa`). Evaporation and condensation after Merkle.
- **Method:** all equations together by Newton's method with the exact matrix, on a mesh around the section in a tunnel (`mesh=tunnel`) or in open water (`mesh=marched`). It runs on the processor in 64 bits.
- **Transition:** `trans=en` places it by the growth of small waves in the layer (`../shared/transition`).

## Run

From the repository's folder. The first time: `julia --project=src -e "using Pkg; Pkg.instantiate()"`.

```
julia --startup-file=no --threads=8 --project=src solvers/hydrofoil/run_case.jl first mesh=marched foil=solvers/hydrofoil/data/naca0012_tmr_sharp.dat nfoil=96 nwake=32 nnormal=48 dn1=1e-5 far=15 re=3e6 mach=0.15 alpha=4 sigma=12 wet=1 turb=sa wdiag=1 vortex=0.3 tupdate=log cfl=20 cflramp=1e4 cflmax=1e8 tol=1e-9
```

For flows and designs on real meshes also install the faster direct solver, once: `julia --project=solvers/shared/linear -e "using Pkg; Pkg.instantiate()"` (400 MB, optional).

This small flow without vapour takes about three minutes and gives a lift coefficient of 0.4407. The state, loads and history go to `solvers/hydrofoil/results/first` (or to the folder named by `HYDROFOIL_RESULTS`). The head of `run_case.jl` explains every key; `sigma` is the cavitation number, and `start=<run>` continues from an earlier run.

| Program | What it does |
|---|---|
| `run_case.jl`, `run_case_low.jl` | one steady or time-accurate flow (`_low`: transition by the low-speed solver's rule, for reading only) |
| `interp_state.jl` | carries a flow to another mesh |
| `cav_modes.jl` | disturbances that grow or decay about a steady flow |
| `cav_adjoint.jl`, `cav_adjoint_en.jl` | exact derivatives of lift, drag, vapour volume and lowest pressure (`_en`: with transition that moves) |
| `design.jl` | improves one section for several operating points, with a flap if wanted; its head explains the problem and the keys |
| `mesh_report.jl`, `cavity_report.jl` | figures about a mesh or a cavity |
| `checks/` | checks on saved flows |

## How long a design takes

`design.jl` settles the flow of each new shape by full Newton steps from the state predicted for it (`fquick=1`, the default); the slower march runs only if that fails. The operating points run side by side, so give it many threads (`--threads=12` or more). On the six-point hydrofoil of `designs/hydrofoil_C97` (448 x 128 cells for each point), twenty iterations of the design took 1.5 hours with 12 threads on a Ryzen 9 5950X that had other work to do. Before January 2027 they took 10.7 hours with 6 threads, one point after the other. The drag of every iteration is the same in all printed digits.

## How far it is proven

- The matrix agrees with differentiated residuals to rounding (1e-14); derivatives of lift, drag and lowest pressure agree with flows settled again to three digits or better (`tools/tests/hydrofoil_solver.jl`).
- **Without vapour** it was compared with the low-speed solver: the lowest pressure on the hydrofoil sections comes out about 0.007 lower.
- **With vapour, compare trends, not lengths.** On the Clark-Y section the computed cavities were 0.44 to 0.85 of the measured length; at larger angles the flow has no steady state and swings.
- Derivatives with a real-water cavity hold only very close by, because the response is not smooth. No design with a cavity in real water has been made with it.
- With `mesh=marched` and `vortex>0`, give `design.jl` the key `vgrad=1`: the derivatives then include the change of the circulation at the outer edge.
