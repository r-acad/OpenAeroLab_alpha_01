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
JOB_TAG=small JOB_CASE=naca0012 JOB_MACH=0.5 JOB_ALPHA=2 JOB_NFOIL=192 JOB_NWAKE=32 JOB_NNORMAL=48 JOB_LEVELS=2,1 JOB_LOAD_TOLS=1e-5,1e-5 JOB_NSTEPS=200,200 julia --startup-file=no --threads=4 --project=src solvers/transonic/drive_case.jl
julia --startup-file=no --threads=4 --project=src solvers/transonic/design/optimize_airfoil.jl results/small tag=try level=1 cl=0.25 mach=0.5 iters=2 method=sqp
```

For real meshes install the faster direct solver first, once: `julia --project=solvers/shared/linear -e "using Pkg; Pkg.instantiate()"` (400 MB, optional).

Together they take about five minutes. The two steps lower the drag by 0.25 % at a lift coefficient of 0.250000000. This mesh is far too coarse for a real design: it only shows that the chain works. Flows go to `results`, designs to `design/runs` (or to the folders named by `TRANSONIC_RESULTS` and `TRANSONIC_DESIGNS`).

## What to know

- **The face flux.** Since 1 January 2027 these programs start with the flux of the app (`lowmach_shear`, `flux_default.jl`); before, they started with the solver's older one (`half_range`), which makes the drag about a fifth too high at Mach 0.15. To repeat an older run that named no flux, set `LUDWIG_KINETIC_FLUX=half_range`, and `JOB_LIMITER=unlimited` for the NACA 0012 preset above Mach 0.3. Each run stores its flux in `summary.toml`, and the tools that read a run warn when theirs is another one.
- On coarse meshes with a shock the new flux settles slowly: at Mach 0.7 with 384 cells around the section the lift stood still to five figures after 320 steps, while the turbulence equation had fallen by less than three orders after 400. With 192 cells it did not settle. The tool says `loads stable false` when that happens.
- The matrix is exact: the solver's own equations run on numbers that carry their derivatives (`exact/exact_lin_dual.jl`). Against differences of the residual it agrees to better than one part in a million, the accuracy of the differences (`exact/check_jacobian.jl`). `STAGE20_JAC=fd` makes it from differences instead, as all runs before January 2027 did, in about three times the time.
- A section designed at one point can lose its gain at a neighbouring Mach number or lift. Name several points (`mp=<mach>:<lift>:<weight>,...`) and check the result beside them.
- Always repeat a design's result on a finer mesh than the one it was made on. The largest lift above all must be read on the fine mesh.
- The angle at which buffet starts depends on the turbulence model. Name the model with the figure.
- The bound on the largest lift at low speed uses the panel method JXfoil. It is a guide, not a proof.

## An option that is off: the stall correction

`LUDWIG_SST_SEPARATION=griffin2026` (read when the code is loaded) switches on the separation correction of the SST model that the low-speed solver also offers (Griffin et al. 2026: a1 0.275 instead of 0.31 where the pressure rises strongly for the local layer, only over a wall). It is not shown to help in this solver. NACA 0012, Mach 0.15, Re 6 million, turbulent from the nose, 197,000 cells, angle raised slowly: largest lift 1.583 at 17.1 degrees with it, 1.620 at 17.9 without; the wind tunnel (grit at 5 % of the chord) has 1.623 at 17.2. At 10 degrees the lift stays the same (+0.02 %) and the drag falls by 1.0 %.
