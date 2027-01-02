# OpenAeroLab

GPU accelerated CFD solvers and the local Ludwig Workbench web app. The repository
contains the LBM and C mesh solver source, the workbenches, their runtime tools, and the
versioned pressure based and LBM solver sources used by the app.

## Install and launch

Download the **complete repository** using **Code → Download ZIP**, extract it to a
writable folder, then run setup at the repository root. Git, Python and Node.js are
not required. Keep the setup console open until it reports **Setup complete**.

| Operating system | One-time setup | Launch | Guide |
| --- | --- | --- | --- |
| Windows 64-bit | Double-click `setup.cmd` | `__Start here!__/Windows/OpenAeroLab.cmd` | [Windows instructions](__Start%20here!__/Windows/README.md) |
| Linux x86-64 / ARM64 | `bash setup.sh` | `bash "__Start here!__/Linux/OpenAeroLab.sh"` | [Linux instructions](__Start%20here!__/Linux/README.md) |
| macOS Intel / Apple Silicon | `bash setup.command` | `bash "__Start here!__/Mac/OpenAeroLab.command"` | [Mac instructions](__Start%20here!__/Mac/README.md) |

Setup reuses any installed **Julia 1.13 or later** (1.13.0, 1.13.5, 1.14, ...), or
downloads the official Julia 1.13.2 archive and verifies its SHA-256 before
installing it privately. On Windows, `setup.cmd` asks
before downloading Julia when it is missing; unattended runs can pass
`--install-julia` or `--no-install-julia`. Setup automatically downloads
the Julia packages and binary artifacts for the web workbenches, JXfoil,
supported solver backends, and CairoMakie reports/renders. It then precompiles
packages and verifies each runtime. Subsequent setup runs reuse downloaded packages;
run setup again after updating the repository. No shared system image is required.

The current CUDA solvers require an NVIDIA GPU and a compatible installed NVIDIA
driver on **Windows or Linux**. The pinned solver environments select CUDA 12.9;
their toolkit libraries download automatically, but system GPU drivers are not
installed by setup. On Windows, setup also installs the
[Microsoft Visual C++ x64 runtime](https://aka.ms/vs/17/release/vc_redist.x64.exe)
when missing, after checking Microsoft's signature; Windows may request administrator authorization.
macOS setup installs the workbenches, JXfoil and Makie;
CUDA solver environments are skipped. Model placement and saved-result viewing
remain available on Mac; Apple/AMD GPU solver support is not implemented.

See [setup options, storage and troubleshooting](tools/install/README.md).

The launcher normally opens at `http://127.0.0.1:8058/` in your default browser. Open Aero Lab for 3D
LBM preparation and results, or Airfoil Lab for section analyses. Airfoil Lab
also has its standalone `apps\airfoil_web\run.cmd` launcher. The workbenches
keep runs, uploaded geometry and result imports in the sibling
`02_PRIVATE_PROJECT_DEVELOPMENT/results` directory; studies stay in `studies`.
Disposable previews, downloads and staging files use
`02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE`. Installation logs are retained
in `02_PRIVATE_PROJECT_DEVELOPMENT/runtime/install_logs`. Set
`LUDWIG_PRIVATE_ROOT` to use another private location. The pressure based and
LBM modes use the bundled, SHA checked solver sources under `solvers/`.

For compressible CFD and the sharp-mesh pressure solver, **Outputs → Save field
snapshots every, minutes** controls elapsed real time, independently of iteration
history updates. The default is 10 minutes; zero disables periodic snapshots.
The timer starts when marching begins and saves at the next committed step after
the interval. Final fields are always saved. **Results → Flow field → Saved
snapshot** opens any saved frame, including after reopening a study. These are
visualization fields, not restart checkpoints. The low-speed C+H adapter remains
final-field-only; LBM and species output retain their existing iteration controls.
Snapshot writes report their elapsed cost in the log, retain all successfully
saved frames, and refuse a write that would leave less than 1 GiB free.

Never put useful source, validation evidence, references, studies or results in
`TEMP_DELETEABLE`. Stop the workbenches and Telegram bridge before clearing it.
The Julia utility `tools/workspace/clean_temp.jl` previews cleanup; `--delete`
performs it and protects registered worktrees and running services. Run it with
`julia --project=third_party/JXfoil`. Auxiliary checkouts must be created with
`tools/workspace/new_aux_worktree.jl` and live inside that same scratch tree.
Development and maintenance scripts use Julia, with browser JavaScript and native
installation/launcher scripts as the application-specific exceptions.

Experimental and published reference datasets are stored separately and are
optional. Matched experimental comparisons and the two cavitation reference
presets require those datasets. The XFOIL executable is also optional; set
`AIRFOIL_XFOIL_EXE` to its installed path. JXfoil runs from the bundled source.

## Solvers beyond the app, and a design

[solvers/README.md](solvers/README.md) lists every solver, what it computes and how far
it is proven. These are started from a command line:
[hydrofoil](solvers/hydrofoil/README.md) (water with vapour, and design),
[transonic](solvers/transonic/README.md) (exact derivatives, drag minimisation, buffet),
[turbulence_box](solvers/turbulence_box/README.md) (eddies near walls) and
[low_speed_stability](solvers/low_speed_stability/README.md).
[designs/hydrofoil_C97](designs/hydrofoil_C97/README.md) is a hydrofoil section made with them,
with its drawing files and what is known about it.
[CHANGES.md](CHANGES.md) lists what is new and which results change.

[Validation](Validation/README.md) compares the solvers with measurements, exact solutions and other
programs, one folder for each case, and says where they are weak.
[studies](studies/README.md) holds the working records behind the solvers. The ZIP download
leaves both out.

## Workbench workflow

Both apps have a setup pane and a large viewport, and neither has menus.

In Aero Lab choose the **Solver** above the setup pane, then work through
**1 Model, 2 Domain, 3 Flow, 4 Mesh, 5 Run and outputs, 6 Results**; Study,
Display and Help follow the steps. See
[apps/ludwig_web/README.md](apps/ludwig_web/README.md#aero-lab).

In Airfoil Lab choose the **Solver** above the setup pane, then work
through the numbered steps of its tab row: **1 Airfoil, 2 Flow, 3 Mesh,
4 Solver settings, 5 Run and outputs, 6 Results**. Each step shows only what the
selected solver uses and ends with its action (Create mesh, Run analysis);
rarely needed settings wait in one closed **Advanced** group per step. Study,
Display, Validation and Help follow the steps. See
[apps/airfoil_web/README.md](apps/airfoil_web/README.md#workflow).

In Aero Lab, open a study or import geometry, place it in the domain, create and
inspect the mesh, choose the output folder and run the analysis. **Results** opens
surface fields, recorded planes and images/files, including results from a saved
study. **Display** changes guides, mesh visibility and contour palette without
discarding loaded results. The colour choices follow JFEM-Boxer: spectrum,
Viridis, Inferno, cool–warm and grayscale. PNGs retain their saved colours.

For a symmetry boundary, step **2 Domain** offers three model placements: leave
the model where it is, centre a full model at Y = 0, or put a prepared half
model against the plane. Leaving it in place permits a manual Y offset and is
restored without moving the model when opening a study. Only the positive-Y
domain is solved.

D3Q19 surface results now include **native wall samples**: each value comes from
one fluid wall cell intersecting one original facet. Results → Surface sampling
selects these samples by default when available; **Facet averages** retains the
older pressure/shear view. Native pressure and Cp keep variation inside a facet
without subdividing the solver STL. Missing samples generate no glyph. The viewer
draws overlapping tangent discs in GPU batches, with radius √3/2 of the local cell
size; gray marks surface outside these footprints. Their areas are display support,
not physical integration weights. This display does not add fluid
cells or modify geometry. Fluid **Surface cell size** controls their resolution.
Native `.lbmw` frames share one `.lbmwg` geometry file identified by SHA-256.
Open a saved study to restore them, or select the frame from Read results; local
file import also retains its matching geometry. For browser uploads, select both
files. The original facet exports remain supported.

D3Q19 uses CPU RAM and two-cell octree groups rather than the GPU mesher's
eight-cell blocks. Its symmetry memory estimate uses the actual positive-side
surface area. Mesh creation still checks available RAM, and Run checks the
generated mesh's measured allocation. Under **Mesh → CPU octree mesh → Time step
and saved-data limits**, studies retain lattice speed, checkpoint retention and
the maximum samples per recorded plane. Sampling affects saved
visualization data, not fluid resolution; checkpoint writing temporarily needs
space for one additional file beyond the chosen retention count.

## Run the command line solver

Run the root setup first. Copy `CASES/TEMPLATE_starter` to a new case,
provide an STL file, and edit its `config.yaml`. Copy
`cases_to_run.example.yaml` to `cases_to_run.yaml`, set the case name, then run
`__Start here!__/Windows/LBM-solver.cmd` or
`bash "__Start here!__/Linux/LBM-solver.sh"`. An installed Julia can also run
`julia --project=src src/main.jl --case /path/to/case`.

The app's default solver modes are development stage models. Inspect each
result's convergence and mesh diagnostics before drawing physical conclusions.

The thermal free-air SST APIs now use the reflected wall or paired wake-cell
coordinates by default, matching the web app's existing setting. The older
clamped coordinate span could double the first-row wall shear. For controlled
reproduction, pass `corrected_wall_metric=false` to both SST advancement and
diagnostics, or set `cfd_sst_wall_metric_correction=false` in the single-block
web configuration. Channel, mixture and cavitation API defaults retain their
legacy setting. This correction changes the SST spatial discretization;
nonorthogonal diffusion remains a separate option that defaults to false.
Historical results retain their recorded settings, and restart checks reject
different numerical sources or effective metric settings.

RANS restart hashes now come from a worker startup snapshot checked before and
after its numerical files load, including the late C+H runtime files. Editing
those files on disk cannot relabel checkpoints from an already running worker.
This records the guarded file-load cohort, including conservative inventory
entries, rather than arbitrary runtime method edits. Older checkpoints without
this provenance start cold; existing result files and visualization fields
remain readable.

The compressible solver has a pseudo-transient Newton-Krylov march (a
development result) for steady airfoils on one C block or a C+H pair
(`src/compressible/cmesh_steady_newton_ka.jl`: `newton_rans_init`,
`newton_rans_march!`, `newton_cold_run`). The flow step solves the true
second-order residual with a finite-difference Jacobian product and a
two-level block-line preconditioner; turbulence takes an implicit SST step;
coarse levels by node skipping provide the starting guess. It runs in Float64
on the CPU and needs a smooth reconstruction: subsonic cases call
`newton_unlimited_reconstruction!`, and cases with shocks use the opt-in
limiter `:venkat_chord` of `set_airfoil_muscl_ka!`, whose smoothing scale is a
fixed fraction of the freestream magnitudes instead of the local cell size
(the existing `:barth` and `:venkat` limiters are unchanged). Airfoil Lab's
**Implicit Newton (CPU)** method runs this march with `:venkat_chord`.
`tools/tests/cmesh_steady_newton.jl` and `cmesh_steady_newton_pair.jl` check
it on small meshes; results on full airfoils are development results, not
validation.

The low-speed solver has exact sensitivities of a settled flow
(`solvers/pbcav_s1030/src/pbcav/sensitivity.jl`): how the lift, drag and moment
change with the angle, with fixed transition stations and with the section's shape.
They come from one solve of the solver's own equations, whose derivatives are taken
through its own code; a change of the shape needs two more meshes, but no second flow.
`sensitivities` first drives the settled flow to the last digits, reports by how much
the loads moved, and stops with an error if the flow was not settled. Predicted
transition stations are held in place; their own influence is given beside.
It covers the k-omega model with its laminar part and separation correction, on
meshes made for the processor. On a C+H mesh of 74,000 cells it takes about six
minutes on eight threads and 20 GB of memory. The app does not use it yet.
`tools/tests/pbcav_sensitivity.jl` compares every derivative with flows settled
again beside it.

## Tests

[![Tests](../../actions/workflows/tests.yml/badge.svg)](../../actions/workflows/tests.yml)

GitHub runs the tests on every push, on Windows machines without a graphics card.
The result is beside each commit and under **Actions**, with a table for each group
of tests and the full logs for 14 days. The same command runs them here:

```
julia --startup-file=no tools/tests/run_all.jl
```

`--list` names the tests and their groups, a group or a test after the command runs
only that, and `--install` first installs the packages they need. The group `gpu`
needs an NVIDIA card and runs only when it is named. A new test file must be listed
in `run_all.jl`; the runner refuses to start until it is.

## Project layout

- `src/`: solver source and command line entry point. See `src/README.md` for the solver map; compressible C-mesh and Species cavitation now have separate source directories.
- `apps/ludwig_web/`: top-level launcher and Aero Lab.
- `apps/airfoil_web/`: Airfoil Lab app and static assets, also hosted by the launcher.
- `tools/`: tools required by the production cavitation driver.
- `tools/install/`: shared setup, verified runtime downloads and launcher helpers.
- `apps/common/`: shared browser integration, native dialogs and workbench styling.
- `__Start here!__/`: Windows, Linux and Mac instructions and launchers.
- `solvers/`: checksum pinned LBM and pressure-solver snapshots used by app backends; the other solvers live under `src/` and `third_party/`.
- `third_party/JXfoil/`: bundled JXfoil package.
- `CASES/TEMPLATE_starter/`: case input template.

Agent notes, tests, validation runs, papers, external reference data, and
temporary output are kept outside this repository in the sibling
`02_PRIVATE_PROJECT_DEVELOPMENT` directory. See `LICENSE` for AGPL-3.0 terms.
