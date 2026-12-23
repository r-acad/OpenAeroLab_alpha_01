# Compressible C-mesh solver

`cmesh_solver_ka.jl` is the KernelAbstractions CPU/GPU carrier. `cmesh_solver.jl` is the CPU-only core: Airfoil Lab uses it for a steady CPU run with the explicit method, and the carrier for GPU runs, time-accurate runs and the Implicit Newton method. Mesh generation and the shared flux, EOS, wall, and outlet modules remain in `../cmesh/`; the cavitation solver also uses the carrier.

Airfoil Lab loads both from `apps/airfoil_web/src/backends/cfd_backend.jl`.

## Implicit Newton march

The carrier includes one implicit method for the steady airfoil, a pseudo-transient Newton-Krylov march (CPU, Float64):

| File | Contents |
| --- | --- |
| `cmesh_steady_newton_ka.jl` | the march on one C block: `newton_rans_march!`, mesh sequencing `newton_cold_run` |
| `cmesh_steady_newton_pair_ka.jl` | the same on a C+H mesh (finite trailing edge): `newton_pair_march!`, `newton_pair_cold_run` |
| `cmesh_steady_newton_linear_ka.jl` | GMRES, line relaxation, coarse operator, Roe blocks of the preconditioner |
| `cmesh_steady_kinetic_blocks_ka.jl` | the 4x4 block matrix and its kinetic blocks |
| `cmesh_steady_newton_sst_ka.jl`, `..._sa_ka.jl`, `..._aft_ka.jl` | implicit SST; optional Spalart-Allmaras and AFT transition |
| `cmesh_steady_diagnostics_ka.jl` | the six equation residuals, the outer mass budget |
| `cmesh_unsteady_newton_ka.jl`, `..._pair_ka.jl` | BDF dual time stepping on the march (optional) |

A level stops when CL and CD have settled. `res_tol` (one value, or one per level; default `Inf`) adds a second condition: the largest of the four flow residuals must also be below `res_tol` times its value on the freshly initialised level. The record of each level says whether the loads test alone held (`loads_settled`) and from which step (`settled_step`).

The face flux and the SST form are constants read from the environment when the solver is loaded (`LUDWIG_KINETIC_FLUX`, `LUDWIG_KINETIC_SHEAR_FLOOR`, `LUDWIG_SST_VARIANT`; `../cmesh/cmesh_flux_core.jl` lists the names). Unset, the library uses the half-range kinetic flux with shear floor 0.3 and the default SST. An unknown name is an error. Airfoil Lab's Newton worker does not rely on these defaults: it runs `lowmach_shear` with shear floor 0.15 on the finest level (0.3 on the two coarse ones, which only provide its start) and `res_tol` 1e-6 on the finest level, and records them in `result.toml`.

The earlier implicit methods (line-implicit, JFNK, the packed CGS2 solver) were removed on 23 December 2026; the Newton march replaces them.
