# Transonic validation cases with the implicit solver, and the marched airfoil mesh

Private development work of 14 November 2026. Results and measurements are in the two "14 November" sections of
[the status report](../../../memory/project_docs/2026-11-13_IMPLICIT_NEWTON_PROTOTYPE_STATUS.md).

## Run a case

From this folder, in PowerShell (CPU only, 16 threads):

```powershell
$env:JOB_CASE="case9"; $env:JOB_MESH="regular"; $env:JOB_KAPPA="0.2"
.\launch_transonic.ps1 my_tag
julia --project=..\..\..\..\01_PUBLIC_PROJECT_REPOSITORY\src plot_transonic.jl results\my_tag
```

`JOB_CASE`: `case9`, `case6` (RAE 2822), `oat15a_2.5`, `oat15a_3.0`, `oat15a_3.1` (the app's steady presets).
`JOB_MESH`: `regular` (the marched mesh; single block, sharp trailing edges) or `app_nested` (the app's
nested-refinement mesh at its fine resolution; needed for OAT15A, because the marched mesh of a blunt section has two
blocks and the implicit solver is single-block so far). `JOB_KAPPA`: the smoothing coefficient of the `:venkat_chord`
limiter; use 0.2 (0.05 also limits boundary-layer profiles and raises the drag). `JOB_WAKE_ASPECT`: aspect-ratio cap
of the marched mesh's first wake rows (empty: the wall spacing is kept to the outlet). Other settings are listed at the
top of `drive_transonic.jl`.

Outputs in `results\my_tag`: `job.log`, `job.err`, `pid.txt`, `history_L4.csv`, `history_L2.csv`, `history_L1.csv`,
`summary.toml`, `surface_cp.csv`, `flow_fields.vts` (includes the limiter factor), `mesh_nodes.jls`, `final_state.jls`,
and `result.png` after plotting.

## The marched mesh (`mesh_regular.jl`)

`regular_transonic_mesh(af; n_foil, n_wake, n_normal, dn1, alpha_deg, ...)` returns `(; mesh, info)`.

- **Sharp trailing edge:** one C block; `mesh.strip` is `nothing`.
- **Blunt trailing edge:** the app's C+H topology. The C block is marched around the foil and two legs that leave the
  base corners along the wake direction; `mesh.strip = (X, Y, NI, NJ, ...)` is the H block between the legs (row 1 on
  the lower leg, column 1 on the base). The strip's edge nodes are the C block's wake nodes bit for bit, and its edge
  cells have the wall spacing, so the cell height is continuous across the legs.
- **`wake_aspect = A`** (off by default): the first-row height at a wake station is at least its spacing divided by A,
  instead of the wall spacing all the way to the outlet. With a blunt edge the strip's cells follow the same rule, so
  the strip widens downstream.

Compare meshes of a blunt section (the app's own C+H mesh has to be exported from the app's environment first):

```powershell
julia --project=..\..\..\..\01_PUBLIC_PROJECT_REPOSITORY\apps\airfoil_web app_ch_mesh_export.jl <dat> 3.0e6 2.5 fine results\mesh_oat15a_ch\app_ch.jls
julia --project=..\..\..\..\01_PUBLIC_PROJECT_REPOSITORY\src mesh_inspect.jl oat15a_2.5 results\mesh_oat15a_ch app_ch regular
```

## Files

| File | What it is |
| --- | --- |
| `drive_transonic.jl`, `launch_transonic.ps1` | The job: fresh mesh, public Newton march with sequencing, exports |
| `mesh_regular.jl` | The marched mesh generator (prototype): offset layers, one growth law, smoothed normals; C+H for blunt edges |
| `mesh_inspect.jl` | Regularity numbers and pictures of a mesh; before/after figure of the app mesh and the marched one |
| `app_ch_mesh_export.jl` | Writes the app's own C+H mesh of a section as node arrays for `mesh_inspect.jl` |
| `ch_smoke.jl` | Light check: the public two-block (C+H) operator accepts a marched blunt mesh and marches on it (explicit) |
| `plot_transonic.jl` | Surface pressure against the measured taps, Mach field with the sonic line, convergence |
| `batch_cases.sh` | The batch behind the first set of results |
| `results/mesh_case9_final/` | `mesh_before_after.png`, `metrics.toml` and the node files of both RAE 2822 meshes |
| `results/mesh_oat15a_ch/` | The same for OAT15A (blunt): the app's C+H mesh against the marched C+H mesh |
| `results/ch_smoke_oat15a/` | The two-block check on the marched OAT15A mesh |

The solver options these runs need (the `:venkat_chord` limiter, `vortex_relax`) are in the public repository since
commit `748ee4b`.

The sonic line in `result.png` is traced on the mesh of cell centres with linear interpolation (it was a staircase
while it was contoured from a one-value-per-cell picture).
