# Implicit airfoil solver benchmark and prototype (13 November 2026)

Private development folder. Nothing here is in the public repository yet. The status and results are in
[the status report](../../memory/project_docs/2026-11-13_IMPLICIT_NEWTON_PROTOTYPE_STATUS.md).

## Run the cold job

```powershell
# fresh Julia process, clock starts before Julia; CPU only, 16 threads
.\launch_cold.ps1 my_tag                 # NACA 2412, M 0.3, Re 3e6, alpha 4 deg
$env:JOB_ALPHA='8.0'; .\launch_cold.ps1 my_tag_a8; Remove-Item Env:JOB_ALPHA
# pictures (outside the job clock) and Telegram
julia --project=..\..\..\01_PUBLIC_PROJECT_REPOSITORY\src plot_cold.jl results\my_tag
julia --project=..\..\..\01_PUBLIC_PROJECT_REPOSITORY\third_party\JXfoil tg_photo.jl results\my_tag\convergence.png "caption"
```

Environment knobs of `drive_cold.jl`: `JOB_FOIL` (XFOIL .dat), `JOB_MACH`, `JOB_ALPHA`, `JOB_RE`, `JOB_LOAD_TOL`
(fine-level load stability, default 1e-4 over 20 steps), `JOB_TAG`. Results go to `results/<tag>/`:
`job.log`, `summary.toml`, `history_L4|L2|L1.csv`, `mesh_nodes.jls`, `final_state.jls`, `flow_fields.vts`.

## Prototype sources (`proto/`, included into module `CMeshSolverKA`)

| File | Content |
| --- | --- |
| `flowlin.jl` | pseudo-time diagonal, block matrix-vector product, sparse copy (diagnostics), trial state, physical step limit |
| `krylov.jl`, `march.jl` | flat-vector GMRES, finite-difference Jacobian action |
| `roeblocks.jl` | first-order Roe face Jacobians for the preconditioner matrix |
| `linesolve.jl` | alternating zebra line relaxation on the 4x4 block matrix (wall-normal lines through the wake cut, streamwise lines) |
| `twogrid.jl` | agglomerated Galerkin coarse operator and the two-level cycle |
| `sst_implicit.jl`, `sst_lines.jl` | implicit SST step (same discrete equations as the public sweep) and its scalar line solver |
| `accel.jl` | reduced-rank extrapolation of the outer iteration |
| `sequencing.jl` | coarse meshes by node skipping and the coarse-to-fine interpolation |
| `rans.jl`, `drive.jl` | the coupled march and the cold-start driver |

## Development worker

`lab_server.jl` is a persistent Julia worker that runs the scripts in `scripts/` one at a time (`run.ps1 <name>`;
logs in `outbox*/`). The numbered scripts `e00` ... `e24` are the experiments in the order they were run; each
header says what it tests. Start a CPU-only worker with `LAB_TAG=B`. Stop a worker by creating `inbox<tag>/STOP`.

## Later additions (13 November, evening)

- `pb/`: the pressure-based (PBCav) steady-mode prototype; see `pb/README.md`.
- `promote_public.jl`: writes the public form of this prototype into `<repo>/src/compressible/cmesh_steady_newton_*.jl`.
- `drive_cold_public.jl`, `launch_cold_public.ps1`: the same cold job through the public functions (no prototype file loaded).
- `batch_final.sh`, `pb/batch_a8.sh`: the batches behind the timed results in the status report.
