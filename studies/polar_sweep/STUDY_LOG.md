# Faster angle sweeps in Airfoil Lab's low-speed solver (23 December 2026, Madrid time)

Why: the user's order "Proceed as you propose" (faster sweeps first, then the ground for 3D). The three-angle GPU sweep
0, 4, 8 degrees (sharp NACA 0012, Re 3e6, 73,728 cells) took 489.1 s through the app, though its three marches took about 22 s each.

## What was slow
1. Every angle ran in a new Julia process: about 90 s of start-up, loading and GPU compilation each time.
2. In the steady mode the previous angle's state is a worse start than a fresh one (table below), and it was refused beyond 2.5 degrees.
3. `remap_columns` (the wall-resolved re-spacing of the mesh) took about 10 s at every angle and in every single run.

## What was changed (public working tree, not committed)
- One process for all angles of a sweep: `workers/lowspeed_host.jl`, `LowspeedSweep` in `lowspeed_backend.jl`.
- From the third angle on, the start is the straight line through the two angles before: `workers/lowspeed_trend.jl`, `lowspeed_angle`.
  Not steady from there: computed again from a fresh start. The time march keeps its rule.
- `mesh_remap.jl`: `run` in `merge_profile` shared `je`, `ln`, `d` with the enclosing function (boxed variables). Two lines now say `local`.

## Starts compared (`polar_probe.jl`, GPU, one warm process, wall seconds with the start)
Steps of 2 degrees (`probe_2deg.tsv`, `probe_2deg_b.tsv`):

| angle | fresh | previous state | previous, projected | line of two | parabola of three | line, k and omega kept |
|---|---|---|---|---|---|---|
| 2 | 34.3 | 50.4 | 35.2 | | | |
| 4 | 34.3 | 43.0 | 34.8 | 25.1 | | 26.0 |
| 6 | 32.6 | | | 21.1 | 22.2 | 25.1 |
| 8 | 33.4 | | | 22.9 | 20.2 | 24.8 |
| 10 | 36.0 | | | 25.0 | 24.8 | 24.8 |
| 12 | 40.7 | | | 25.9 | 23.5 | 27.2 |
| 14 | 48.2 | | | 34.4 | 26.7 | 30.9 |

- All 36 runs steady (two of them warm-ups); CL and CD agree with the fresh start to 2.1e-8 and 9.1e-10. Sum over 4 to 14 degrees: line 154.3 s, fresh 225.3 s (0.685).
- Sum over 6 to 14: line 129.2, parabola 117.4, fresh 191.0. The parabola saves another tenth, mostly at 14 degrees; the line is kept (it amplifies less).

Steps of 4 degrees (`probe_4deg.tsv`): 8 deg 33.0 fresh, 29.1 line; 12 deg 40.5, 36.1; 16 deg 63.8, 47.2 (CL 1.5104, near the stall). The line is allowed up to 4 degrees.

## Checks
- Same digits in one process and in a process per angle: CPU smoke mesh, three angles (161.6 s against 242.4 s side by side), and `tools/tests/lowspeed_sweep.jl`.
- GPU: a single run in its own process gives the sweep process's digits (0 deg, 107 steps, CL -1.1250801714743897e-7) with OPENBLAS_NUM_THREADS=1, and the
  afternoon's digits (99 steps, -1.133745767017242e-7) without the setting: the maths library's threads change the rounding, not the process (`blas_check.jl`).
- `remap_columns`: 9.76 s before, 0.31 s after, the same mesh SHA-256 (baf2db48..., 086dd245...). `merge_profile` on 300 random laws: 220 built with identical
  bits, 80 refused with the same words (`remap_same.jl`). A scan of the solver's 1,651 methods finds nine more with boxed variables, all in outer loops that run once per step or per mesh (`box_scan.jl`); left.
- The manifest is renewed; saved flows of earlier jobs are refused as an initial flow, as after every change of the solver's source.

## Through the app (`app_gpu_sweeps.txt`; GPU, sharp NACA 0012, Re 3e6, 73,728 cells)
- 0, 4, 8 degrees, quiet machine: **280.8 s** (489.1 s before). 35 s of it is the app starting and 46 s the solver's one-time rebuild and load after the
  source change. Workers: 130, 42 and 34 s. An earlier run beside eight tests, without the mesh fix: 316.6 s.
- 0 to 14 degrees in steps of 2: **354.5 s**, all eight steady, CL and CD equal to the fresh starts of the probe to 7.7e-9 and 6.8e-10.
- NACA 4412 with a 1 % flap, 175,104 cells, 0, 2, 4 degrees, beside tests: 747.0 s, steady in 177, 189 and 148 steps; at 4 degrees CL 1.2040140, CD 0.01340898 (single run of
  the afternoon: 1.20401397, 0.01340899).
- Of the first angle's 130 s, about 85 pass between taking the GPU and the first step, nearly all of it compilation of GPU code. This is the largest piece left.

## Independent review (one agent, read-only) and what was done
No wrong loads, hang or lost GPU lock found. Fixed: a test fixture that cut the workers' text (`lowspeed_native_cache_probe.jl`); the convergence chart of a repeated angle; the first
attempt's files, now moved to `trend_start`; a 90 s pause after 20 minutes on the GPU; three texts; `close_sweep!` after a failed registration; two tests that could not fail (one
process per sweep, the log line `lowspeed_angle` looks for). Saved flows of jobs before the mesh fix are refused as an initial flow (new source hash).

## Tests, all exit 0
lowspeed_sweep (17, 9, 10, 21), lowspeed_native_cache (60), lowspeed_initial_flow (23, 17, 16), lowspeed_steady_mode (26, 7), pbcav_steady_march (90), pbcav_airfoil_geometry (208, 75, 10),
pbcav_snapshot_guard, solver_fidelity, airfoil_result_locations, airfoil_experimental_admission, web_markup, airfoil_workflow_component, lowspeed_auto_geometry.

## Time march through the sweep process (smoke mesh, CPU, 4 threads, 0 and 2 degrees; read 23 Dec 19:45 Madrid)
Both angles STEADY, 544.7 s in all, beside GPU tests: 0 degrees after 1,283 steps (CL -8.927344e-5, CD 0.0081555868); 2 degrees after 1,068 steps from the "checked warm state
from alpha 0.000 deg" (CL 0.2314761, CD 0.0089415481). The time march keeps its own starting rule in the shared process. A first try was cut by my own 590 s limit.
