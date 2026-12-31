# GPU code compiled once (23 Dec 2026, times in Madrid)

Question: of the first angle's 130 s in Airfoil Lab about 85 pass between taking the GPU and the first step, nearly all compilation. Can that be stored?
Answer: yes. The first angle's worker takes 69 s instead of 130 s, with the same digits. In the public working tree, not committed.

## How
- The solver package gets a second variant, chosen by a Julia preference (`gpu_code`), which loads CUDA and runs two tiny GPU cases while it is compiled
  (`gpu_precompile_workload.jl`: a sharp edge; a blunt edge with a flap; then the accelerated steps and all sizes of the line solver). GPUCompiler's disk
  cache keeps the finished GPU programs. The app selects both with `apps/airfoil_web/gpu_code/Project.toml`, for GPU runs only.
- A package beside the solver does NOT work (`gpucache/`): Julia 1.12 and later store GPU kernels only with the package that defines them; 0 of 109 were
  kept. GPUCompiler's own test marks that case as broken. It gained only the host code (87 s instead of 130 s after loading CUDA).
- Stored now: 115 of 118 kernels. The other three are the fill kernels of CUDA's support library, called from about 50 places; left.

## Measured with `first_solve.jl` (NACA 0012, 4 degrees, 73,728 cells; from the GPU lock to the steady solution, `results/`)
| | seconds |
|---|---|
| before (`none.txt`) | 132.6 |
| first variant, 105 of 118 kernels (`variant_ready.txt`) | 53.8 |
| wider preparation, 115 of 118 (`covered_ready.txt`) | 51.0 |
| the second solution in the same process | about 35 |
CL 0.4361588613600523, CD 0.009468605724238032 in every one.

## Through the app (`results/app_a.txt`; the tests ran beside it)
| job | before | after |
|---|---|---|
| 0, 4, 8 degrees, first job after an update (prepares) | 280.8 s (46 s of it a one-time CPU rebuild) | 349.2 s |
| 0, 4, 8 degrees, every later job | not measured without that rebuild | 155.7 s |
| worker of the first angle | 129.8 s | 69.1 s |
| 4 degrees alone | - | 78.5 s |
| NACA 4412, 1 % flap, 0, 2, 4 degrees, 175,104 cells | 747.0 s (beside tests) | 593.0 s (beside tests) |
All angles steady; steps, CL and CD of the three NACA 0012 angles identical to the last digit to `../polar_sweep/app_gpu_sweeps.txt`.

## Checks
- The run switches stored with the variant are the plain package's (`stored_switches.txt`), and loading it does not put the process on the GPU.
- New test `tools/tests/lowspeed_gpu_code.jl` (GPU hidden): same arithmetic in both variants, compiled once and under the lock, fallback to the plain package.
- Tests, all exit 0: lowspeed_gpu_code 9, lowspeed_native_cache 60, lowspeed_sweep (17, 9, 10, 21), pbcav_snapshot_guard 8, lowspeed_initial_flow, lowspeed_steady_mode,
  web_markup, pbcav_steady_march 90, solver_fidelity, airfoil_workflow_component, lowspeed_auto_geometry, airfoil_result_locations,
  airfoil_experimental_admission, pbcav_airfoil_geometry.

## Independent review and what it changed (after the numbers above were taken)
No wrong results and no stale programs found. Seven findings, all acted on:
1. a cancelled sweep left the GPU lock behind: the app now remembers the process and releases its lock; 2. the tests could pass without the variant: they now
check it; 3. a failed preparation was repeated by every job: it is tried again after an hour or after a change of the solver, and its reason is in the log;
4. without a GPU an empty variant could be stored: now refused; 5. the lock was waited for twice: the run that prepares keeps it; 6. the solver's own GPU check
was missing in the preparation; 7. a damaged cache was compiled without the lock.
Found by the test on the real GPU: Windows makes no temporary file in a folder of more than 246 characters, and GPUCompiler writes its programs through one
(`path_limit.jl`: a file at the end of a longer path can be written, the temporary one not). Such an installation now uses the plain package and says so.
The private root of this workspace leaves 33 characters.
Tests after the fixes, all exit 0 (21:00): lowspeed_gpu_code 13 with the GPU hidden and 6 on the real GPU (120 kernels, 3 compiled in the run, 117 programs
on disk), lowspeed_sweep (20, 9, 10, 21), lowspeed_native_cache 60, lowspeed_initial_flow (12, 23, 17, 16), lowspeed_steady_mode (26, 7), pbcav_steady_march 90,
pbcav_airfoil_geometry (208, 75, 10), solver_fidelity (52, 18, 6, 16, 18), web_markup (8, 9, 9, 30, 2), pbcav_snapshot_guard 8.
