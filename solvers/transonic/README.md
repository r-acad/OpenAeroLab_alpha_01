# Transonic tools

These programs work on the compressible solver of the app (`src/compressible`, `src/cmesh`). They start a flow, take its exact matrix, and use that for derivatives, design and the growth of disturbances.

| Folder or program | What it does |
|---|---|
| `drive_case.jl` | marches one section to a steady flow; settings are environment variables `JOB_...`, explained in its head. For the largest lift raise the angle slowly from an attached flow, e.g. `JOB_ALPHA=10 JOB_MESH_ALPHA=16 JOB_ALPHA_RAMP=14.5:0.1,19.5:0.03 JOB_CL_START=100`: near the stall a cold start stalls on its coarse meshes and may stay stalled |
| `exact/` | the exact matrix of a steady flow; its check; derivatives of lift and drag with angle, Mach number and shape |
| `design/` | lowers the drag of a section at a fixed lift, with bounds on thickness, moment, nose radius, largest lift at low speed and buffet; exports STEP |
| `unsteady/` | disturbances that grow or decay about a steady flow (buffet), and time-accurate runs started from them |

## Run

From the repository's folder, in a POSIX shell (Git Bash on Windows). The first line marches a small case, the second takes two steps of the design tool from it:

```
JOB_TAG=small JOB_CASE=naca0012 JOB_MACH=0.7 JOB_ALPHA=2 JOB_NFOIL=192 JOB_NWAKE=32 JOB_NNORMAL=48 JOB_LEVELS=2,1 JOB_LOAD_TOLS=1e-5,1e-5 JOB_NSTEPS=200,200 julia --startup-file=no --threads=4 --project=src solvers/transonic/drive_case.jl
julia --startup-file=no --threads=4 --project=src solvers/transonic/design/optimize_airfoil.jl results/small tag=try level=1 cl=0.3 mach=0.7 iters=2 method=sqp
```

Together they take about five minutes. The two steps lower the drag by 0.63 % at a lift coefficient of 0.300000000. This mesh is far too coarse for a real design: it only shows that the chain works. Flows go to `results`, designs to `design/runs` (or to the folders named by `TRANSONIC_RESULTS` and `TRANSONIC_DESIGNS`).

## What to know

- The matrix agrees with differences of the residual to better than one part in a million (`exact/check_jacobian.jl`).
- A section designed at one point can lose its gain at a neighbouring Mach number or lift. Name several points (`mp=<mach>:<lift>:<weight>,...`) and check the result beside them.
- Always repeat a design's result on a finer mesh than the one it was made on. The largest lift above all must be read on the fine mesh.
- The angle at which buffet starts depends on the turbulence model. Name the model with the figure.
- The bound on the largest lift at low speed uses the panel method JXfoil. It is a guide, not a proof.
