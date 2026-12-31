# Two-block (C+H) implicit Newton march: private prototype

Private development work of 14 November 2026. It lets the implicit Newton-Krylov airfoil march of the public
repository (`src/compressible/cmesh_steady_newton_ka.jl`, single block) run on a C+H mesh, which is how blunt trailing
edges are meshed. Results are in the section "14 November, third part" of
[the status report](../../../memory/project_docs/2026-11-13_IMPLICIT_NEWTON_PROTOTYPE_STATUS.md).

Nothing public is changed: `pair_newton.jl` is loaded into the solver module after the public sources and only adds
functions.

## Run

From this folder, in PowerShell (CPU only, 16 threads):

```powershell
$env:JOB_CASE="oat15a_2.5"; $env:JOB_KAPPA="0.2"
.\launch_ch.ps1 my_tag
julia --project=..\..\..\..\01_PUBLIC_PROJECT_REPOSITORY\src ..\transonic\plot_transonic.jl results\my_tag
```

`JOB_CASE`: `oat15a_1.5`, `oat15a_2.5`, `oat15a_3.0` (blunt sections only; sharp ones use `..\transonic`). Other settings
are listed at the top of `drive_ch.jl`. The mesh is the marched C+H mesh of `..\transonic\mesh_regular.jl` with the wake
rule (aspect ratio 200).

Light checks (the SST kernel against the public one, the interface flux, a short coarse march):

```powershell
julia --startup-file=no --threads=16 --project=..\..\..\..\01_PUBLIC_PROJECT_REPOSITORY\src check_pair.jl 40
```

## How it works

- **Two standard blocks.** The C block is unchanged. The strip is stored with the base as its wall (i across the strip
  from the upper leg to the lower leg, j downstream from the base), so it is an ordinary block with no wake range: the
  wall flux, the wall loads, the SST wall rows, the wall distance and the outlet come from the public single-block
  code. Its two i ends are the interfaces with the C block's wake rows.
- **Coupling.** Ghost cells of each block hold the other block's cells. The reconstruction tables of the interface
  cells carry the true neighbour geometry. The interface flux is computed once and written to both blocks, so the
  pair is conservative by construction. The SST stencils of the interface cells use the neighbour's centre.
- **Linear solves.** Line relaxation and the two-level cycle of the single-block method, carried over: the wake lines
  run from the outer boundary down a lower-leg column, across the strip and up the upper-leg column in one
  block-tridiagonal solve, and the coarse level holds the aggregates of both blocks in one sparse system. A first
  version that treated the blocks separately needed 30 to 40 Krylov iterations per step (5 to 13 now) and its
  k-equation solve did not converge within 60 iterations (5 to 15 now).

## Files

| File | What it is |
| --- | --- |
| `pair_newton.jl` | The prototype: pair build, ghost exchange, residual, implicit SST, flow step, march, sequencing |
| `ch_common.jl` | Loads the public sources and the prototype; cases, mesh and solver builders |
| `drive_ch.jl`, `launch_ch.ps1` | The job: fresh mesh, cold start with three mesh levels, exports |
| `check_pair.jl` | Light checks |
| `results/` | One folder per job: `job.log`, histories, `summary.toml`, fields of both blocks, `result.png` |

## Limits

- CPU and Float64 only, as the single-block march.
- Private: not in the public repository, no test there yet.
- The prolongation between mesh levels is the single-block one per block (it does not use the other block's values at
  the interface; it only sets the starting guess).
- The base's own boundary layer is not resolved by the mesh.
