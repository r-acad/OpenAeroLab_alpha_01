# A linear solver that scales (from 23 Dec 2026, times in Madrid)

Question: what does the low-speed solver need to stay efficient on larger 2D meshes, and later in 3D? (Item 2 of the order the user approved on 23 Dec;
3D itself stays deferred.) All changes are in the public working tree, not committed.

## 1. Where an iteration's time goes (`iteration_cost.jl`; sharp NACA 0012, 4 degrees, RTX 3080)
| cells | linear iterations a step | ms an iteration | pressure cycle | one sweep across the wall | one sweep along the wall |
|---|---|---|---|---|---|
| 73,728 (the app's Standard) | 50 | 3.96 | 1.72 | 0.22 | 0.25 |
| 294,912 (the same mesh refined once; NOT the app's Fine) | 74 | 19.56 | 3.83 | 0.57 | 3.87 |
The solver spends about 80 % of a step in this loop. Mesh lines of more than 1,024 cells did not fit the parallel line solver and took the serial one.
The five cost runs of 20:31-20:36 held a GPU lock in a private folder, not the shared one (my mistake; no other GPU job of ours ran, and the solver's own GPU
check was active). Corrected in the scripts at 21:12; `gpu_lock.jl` now also refuses at once when a process asks for the lock it already holds.

## 2. Long lines in parts: `PB_LINE_SOLVER=pcr_split` (opt-in in the solver, the default of the app's GPU runs)
- A line of more than 512 cells is cut into 2 or 4 interleaved parts by one or two reduction steps while it is loaded; the parts are solved as before. The
  arithmetic is that of `pcr`: up to 1,024 cells the results are the same to the last digit.
- `split_bench.jl` (`results/split_gpu.txt`): 96 lines of 1,536 cells 0.19 ms, serial 1.96 ms; 96 lines of 768 cells 0.074 ms, before 0.115 ms.
- On the momentum matrices of one mesh both agree with the serial solver to 3e-16 (`results/accuracy_1.txt`; only its 1,152-cell lines use the split; pressure and
  k/omega lines were not measured there). Two runs take nearly the same iterations a step: in the first 53 steps 11 differ, by one (`results/steps_1_*.csv`; this log
  first said none). The number of steps to the end varies by chance.
- Like every PCR it loses digits on a nearly singular line, where the serial solver does not (review, row margin 1e-8: 1.4e-9 to 2.8e-9 of the solution). Fine in a
  preconditioner or a sweep whose residual is checked, not as a final answer.
| case | before | after |
|---|---|---|
| 294,912 cells, ms an iteration | 19.56 | 12.04 |
| 294,912 cells, the whole solution | 246.1 s (169 steps) | 174.1 s (183 steps) |
| 700,416 cells (the app's Fine with a blunt edge), ms an iteration | 95.26 | 29.46 |
| the app: NACA 4412, 1 % flap, 0, 2, 4 degrees, 175,104 cells | 593.0 s (beside tests; `../gpu_start/results/app_a.txt`) | 519.7 s, the same digits |
Test: `tools/tests/pbcav_line_split.jl` (75).

## 3. Fine on a blunt edge could not run
- The pressure solver ends on one line through the wake, solved with a stored inverse of at most 700 cells. Fine needs 1,200 (`results/mesh_lines.txt`), so every
  Fine run with a blunt edge was refused at the start. Limit now 2,048; hierarchies within the old limit are unchanged.
- The start on the mesh coarsened once (175,104 cells) diverged twice (steps 31 and 66) and took 4 s a step (`results/fine_flap_one_level_start.log`; stopped by me). A coarsened mesh of
  more than 100,000 cells now starts from its own coarsening: the start settled after 134 s. Meshes of up to 400,000 cells are not affected.
- The run after that start still ended NOT_REACHED at step 152 (1,442.6 s for the job): 14 steps refused because the k and omega solves did not reach their tolerance
  (`results/fine_flap_nested_start.log`, `fine_flap_nested_rejections.csv`). Section 4 cures it.
- A 2 % base (NACA 0012 opened to 0.02 chord) is now stopped by a mesh check, not by the solver: size ratio along the cut 1.207, limit 1.2. Open.

## 4. The k and omega solves on Fine: accelerated sweeps (`PBConfig.turb_accel`, set by the steady mode only)
- A solve that has used its first 50 line sweeps goes on with the same sweeps, their corrections combined to the least residual over the last 20 (truncated GCR).
  Within 50 sweeps the arithmetic is unchanged; every other caller is unchanged.
- On a hard constructed system (test): 195 plain sweeps, 20 accelerated. On 35 stored systems of a small mesh only 6 to 12 % fewer (review). Fine is what it is for.
- The first GPU version called a matrix routine that Julia 1.13 with CUDA 5.10 sends to the processor's library (`app_f`, failed; the app fell back to the plain
  package as designed). Now the solver's own kernels.
- **Fine with a flap, through the app (`app_g`, NACA 4412, 1 % flap, 4 degrees, Re 3e6, 700,416 cells): STEADY after 298 steps, no refused step, 175 accelerated solves.**
  Start 134.7 s, march 2,232 s, job 2,607 s with the GPU code's preparation. CL 1.199604, CD 0.0135781 (`results/fine_flap_steady*`). Standard (175,104 cells):
  1.204014, 0.0134090. The loads were at these six digits from about step 175 (1,222 s); the strict stop on the residuals took the rest. Picture `results/fine_flap.png`.
- Sharp Fine (127,232 cells, `app_s`): 137 s, 137 steps.

## 5. What still grows with the mesh: iterations a step
About 66 to 81 a step on the flap's Standard mesh, 150 rising to 330 on Fine. Test from one stored state on Fine, step 30 (`results/variants_2.txt`, `variants_3.txt`):
| momentum sweeps / pressure cycles / SIMPLEC factor | iterations a step | s a step |
|---|---|---|
| 1 / 1 / 0.95 (in use) | 154 | 4.6 to 5.2 |
| 2 / 1 / 0.95 | 130 | 4.7 |
| 10 / 1 / 0.95 | 128 | 10.6 |
| 10 / 4 / 0.95 (both nearly exact) | 129 | 14.6 |
| 1 / 1 / 0.99 | 134 | 4.05 |
| 2 / 1 / 0.99 | 121 | 4.4 |
| 10 / 4 / 0.99 | 119 | 13.6 |
| 2 / 1 / 0.999 | 343 | 12.0 |
| 1 / 1 / 0.8 | 518 | 15.2 |
Reading: with both inner solves nearly exact the count hardly falls, so the limit is the approximation of the pressure-velocity coupling itself (SIMPLEC's Schur
operator), not the sweeps or the multigrid. 0.99 would save 12 % here and lies next to a cliff (0.999): not adopted. Next: a better Schur approximation (a commutator
form that keeps convection and diffusion) or a multigrid over the coupled system; either must also work in 3D.

## 6. Independent review (23 Dec, read-only) and what was done
No error found in the numerics. Findings and fixes:
1. The refusal added to `gpu_lock.jl` (a process that asks for the lock it holds) broke Aero Lab: a second GPU case would have frozen the workbench server for three
   minutes. Now only a caller that says `once=true` (the low-speed worker) is refused; tested in `lowspeed_sweep.jl`.
2. The nested start could end a run when its own start had used up the time: now it falls back to the full mesh. The limits of time and steps, and a stop, count for the
   whole start. A nested start that was tried and not used is named in the receipt. Tested in `pbcav_steady_march.jl`.
3. This log's claims corrected above. 4. Fine is now read to its end (section 4).
5. A refusal by the coarsest pressure operator now ends a march as NOT_REACHED, not as an error. Texts that still named 700 cells corrected.

## 7. Why the iterations grow, and three cures compared (24 Dec)
Case: NACA 4412 with a 1 % flap, 4 degrees, Re 3e6. Late in a run a few patterns of the residual dominate: early steps reach a million-fold reduction in about 50
iterations, late ones need 80 to 90 for a factor of 40 (`demand.jl`, `results/demand_1.csv`). Tests on early states mislead; use late ones.

**Not the cause or no gain.** Looser absolute stop of the solve (0.3, 1, 3: the same time on 43,776 cells; 10 fails, `stop_0.txt`). Another error norm with relative stops
(robust, 306 to 449 steps, `norm_0.txt`). Other pressure blocks: wall-aware, commutator form, back-substitution (all worse, `resp_lab.jl`).

**A. Correction from the mesh with every second node** (`linsolve_coarse.jl`: the coupled system formed again there, SIMPLEC before and after, 2 to 5 FGMRES iterations on
the coarse system). Fewer iterations, no less time: each costs three times as much.
| whole Standard run (`coarse_1.txt`) | iterations | s |
|---|---|---|
| SIMPLEC, factor 0.95 (in use) | 12,575 | 116 |
| with 3 coarse iterations | 6,583 | 183 |
| with 2 coarse iterations | 6,177 | 151 |
On Fine, eight late steps: 216 iterations in 25.7 s against 583 in 21.2 s (`coarse_2.txt`, `aufine_late.txt`). The times of `lab_2.txt` are void: the card's memory was full (9.8 of
10.2 GB) and data were swapped; its iteration counts stand (249 without, 36 to 65 with the correction). Not adopted.

**B. Keeping the 10 to 20 worst search directions from solve to solve** (`linsolve_recycle.jl`): more iterations and no less time on two small cases and on a late Standard state (`recycle_1.txt`).
Not adopted.

**C. The SIMPLEC factor (`PB_CPL_AU`), the one that works.** It is in the preconditioner only: same solution at any value. The best value follows the mesh:
| case | best factor | iterations there | at 0.95 |
|---|---|---|---|
| small sharp section, processor, whole run | 0.80 to 0.90 | 1,714 | 2,475 |
| Standard with flap, 175,104 cells, whole run (`au_1.txt`) | 0.97 | 10,522 (97.6 s) | 12,575 (116.4 s) |
| Fine with flap, 700,416 cells, eight early steps (`aufine_early.txt`) | 0.97 | 382 | 429 |
| Fine, eight late steps (`aufine_late.txt`) | 0.99 | 224 (10.9 s) | 583 (21.2 s) |
A tuner that tries other values during the run (`au_tuner.jl`) finds them on the small cases but costs steps on Standard (186 and 196 against 170: the change disturbs the Anderson
acceleration), 115.7 s: no gain, not adopted. Section 5's reading ("the limit is SIMPLEC's Schur operator") stands, but most of its growth with the mesh came from one fixed number.
Rule under test: 1 - factor = 0.03 sqrt(175,104 / cells), in proportion to the cell size.

**The rule in whole runs** (`factor_runs.jl`; RTX 3080; same CL and CD to eight digits within a case; `results/factor_*.txt`):
| case | 0.95 | the rule's value | other values |
|---|---|---|---|
| 43,776 cells, flap, 4 degrees, from nothing | 63.7 s | 0.94: 58.5 s | 0.9: 63.8, 0.97: 68.5 |
| 73,728 cells, sharp, 4 degrees | 22.2 s | 0.954: 20.9 s | 0.97: 19.6, 0.98: 21.2 |
| 73,728 cells, sharp, 14 degrees | 27.5 s | 0.954: 27.0 s | 0.97: 27.0, 0.98: 32.4 |
| 175,104 cells, flap, 4 degrees | 113 to 116 s | 0.97: 97.6 s | 0.98: 107.5 |
| 175,104 cells, flap, 10 degrees | not finished in 200 s (residual 1.2e-5) | 0.97: not finished in 200 s (6.1e-5) | |
Adopted as `PB_CPL_AU=mesh`: small gains below 100,000 cells, about 15 % on Standard, about half the late iterations on Fine.

## 8. A relative goal for the early steps (24 Dec)
The steady mode solved each step to an absolute residual (0.3). From nothing on the small mesh that costs 100 to 200 iterations a step, and a third of the start's work goes into solves
that hit the limit of 300 and are refused (`start_hist.jl`). With a relative goal as well, a solve ends at the factor `cpl_eta` or at 0.3, whichever is first:
| 43,776 cells, flap (`eta_0*.txt`), s | none | 1e-5 | 1e-6 | others |
|---|---|---|---|---|
| 0 degrees | 36.6 | 37.3 | 47.3 | |
| 4 degrees | 62.9 | 42.8 | 55.4 | 3e-5: 57.7, 1e-7: 56.1 |
| 10 degrees | 81.3 | 67.8 | 64.3 | |
| 8 degrees | no end in 90 s | no end in 90 s | no end in 90 s | |
The number of steps varies by chance from run to run, so single gains mean little. Taken together: 148 s against 181 s, never more than 2 % slower. 1e-4 and looser stall (processor).
Adopted: `SteadyOptions.cpl_eta = 1e-5`. At 8 degrees this small mesh does not settle with any setting: the start is then not used and the full mesh starts from nothing, as before.
A fixed factor of 0.97 on this mesh, with 1e-5, took 209 steps instead of 145 (`eta_1.txt`): the factor must follow the mesh in the start too, which `mesh` does.

The time march is unchanged to the last bit with these changes (`same_march.jl`, 60 steps, two settings).

## 9. Independent review of the day's changes (24 Dec) and what followed
One reviewer, who had not seen our reading, checked the solver and app changes (factor by mesh, relative goal, laminar nose, thick bases). Solver changes: sound. Findings and what was done:
1. **A sweep with a predicted transition started from a trend that can blow up.** The trend extends k as x (x/y)^r; where a cell is laminar at one angle and turbulent at the next, y is
   almost zero. The app then computed the angle again, so no wrong result, only lost time. Now such a sweep starts every angle fresh (`_lowspeed_start`; test in `lowspeed_transition.jl`).
2. **The laminar zone was thinner than the layer below Re 5e4** (0.02 chords). Now `laminar_depth` = max(0.02, 8/sqrt(Re)): unchanged from Re 1.6e5 up.
3. **Fixed texts said "fully turbulent"** whatever the option (stall preset, polar note, solver note, Ladson's reference). They follow the option now; the stall preset sets it back.
4. **`PB_SST_LAMINAR` was ignored without a turbulence model.** Now refused.
5. **Tests added:** eddy viscosity exactly zero between cells of the zone; a cambered section with unequal stations; the start from the coarsened mesh with its own zone (same lift to
   2.5e-10 relative); the refusals.
One test of the set failed after the installation: `pbcav_snapshot_guard` loads `lowspeed_backend.jl` alone, which used the new `lowspeed_transition.jl` without including it. The include now
stands in the file that needs it; the test passes (8 of 8).

## 10. Whole runs through the app with the day's changes (24 Dec, `chain_c24.sh`; RTX 3080; every run STEADY)
| case | before | now | loads |
|---|---|---|---|
| Fine with flap, 4412, 4 degrees, 700,416 cells: march | 2,232 s | 1,505 s (391 steps) | CL 1.1996039, CD 0.0135781, as before |
| the same, whole job (both with the preparation of the GPU code) | 2,607 s | 1,850 s | |
| Standard with flap, 4412, 0, 2, 4 degrees: marches | 111 + 135 + 111 = 357 s | 97 + 127 + 100 = 324 s | equal to 7 digits (CL) and 6 (CD) |
| Standard with flap, 8 degrees: start and march | not run | 90 + 156 s (223 steps) | CL 1.618686, CD 0.0174358 |
The sweep's whole job took 648.6 s against 519.7 s: it ran first in a new test folder and so prepared the GPU code (about two minutes), which the earlier one, third in its folder, found
ready. A repetition under equal conditions follows below. At 8 degrees the small mesh of section 8 did not settle; the app's case, on the full Standard mesh, does.
**The repetition, on a quiet machine with the GPU code ready** (`results/app_s2.txt`, second job in its folder like the 519.7 s run): 496.6 s for the whole job, marches 96 + 127 + 99 = 323 s, starts
57 + 36 + 0 s against 37 + 39 + 0 s (at 0 degrees the small mesh took about 200 steps instead of 150: chance, as in section 8). So 4 % on the whole sweep, 10 % on the marches. The same loads to the last
digit in three runs. A test folder with a long name (`c24b_sweep`) cannot keep the prepared GPU code (Windows path length): the run says so and compiles as it goes, 564.8 s.

**Installed and pushed, 24 Dec:** public 6788570 (solver) and 4c53174 (Airfoil Lab), branch `low-speed-large-meshes`. Final tests on the installed version (`finish_c24.sh`, `results/tests_c24b/summary.txt`):
24 of 24 scripts; the GPU check (`results/app_c24b_confirm.txt`) repeats both nose cases to the last digit after the review's corrections.
