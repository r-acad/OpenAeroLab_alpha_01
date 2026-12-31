# HL2 · Which coupled linear solver settings let the refined 14° case advance?

Draft of 23 December 2026, private numerical study. Review and register before any solve on an HL1 field. HL1 (`../high_lift_drag`) stays closed and unchanged. 2D only. No solver source, public default or acceptance tolerance changes.

## 1. Decision

Can a setting that the installed solver already exposes make the refined HL1 grid affordable at unchanged accuracy, without harming the Lab grid? If yes, use it to obtain the refined 14° result that HL1 could not score. If no, record that and stop.

## 2. What is already known, and the hypothesis

- HL1's refined run (A2-M*, 127,232 cells) used the Lab mesh's preconditioner settings, `PB_CPL_AU=0.8` and restart 30. Its median step over the last 100 steps was 0.0044. Of its 166 rejections 165 were failed linear solves (cap 300 iterations).
- The October A2 study registered `PB_CPL_AU=0.99` for this grid family (`2026-10-23_A2_NACA0012_TMR_REGISTRATION.md`, 4.2 and 4.4), with 0.95 as its fallback. On 127,232 cells at 15° its two medium-grid runs were STEADY in 921 and 1,062 steps, 5,096 and 5,894 s. The knob's own description names A2's high-aspect-ratio near wake. HL1's plan did not carry this setting over.
- `cpl_au` acts in the preconditioner only. The equation, its right side, the stopping test on the true residual and every step tolerance do not contain it.
- October also differed in incidence (15°), inlet turbulence, the turbulence update's relaxation, the grid generator and the solver revision. Since 11 November the linear solve is accepted only on its recomputed true residual, the very test HL1's solves missed. The history alone therefore does not prove the cause.

**Hypothesis.** The refined run stalled because 0.8 is a poor preconditioner setting for that grid's thin wall and wake cells. A value near 0.99 restores large steps.

## 3. Stage A · identical frozen linear systems (`probe.jl`, minutes)

Load a sealed HL1 checkpoint on its own grid. Assemble the first outer iteration of a step exactly as `pimple_step!` does. Solve that one system J dx = R with each setting to the solver's own target, max(0.1 |r0|, 0.1), on the explicitly recomputed residual, at most 300 iterations.

- **Systems.** Refined checkpoint at four steps: its saved next step (about 0.0071), 0.02, 0.0625 and 0.25. Lab checkpoint with the far field turned to 14.5° (the first step of a polar continuation, because the settled 14° field leaves almost nothing to solve) at 0.0625 and 0.25. This represents polar increments below 1.5°. The worker starts the usual 2° increment at a step of 0.00025.
- **Settings (au / restart / sweeps / V-cycles).** Baseline 0.8/30/1/1. Then 0.9/30, 0.95/30, 0.99/30, 0.8/60, 0.95/60, 0.99/60, 0.99/120, all with 1/1. Then 0.99/30/2/1 and 0.99/30/1/2.
- **Timing.** A warm-up on every size is discarded. Each system is then solved twice after its GPU graphs are captured; iterations and residual must agree exactly. Every setting gets a second such pass later, in reverse order. The shortest of the four times counts, so a passing slowdown of the machine is not held against a setting.
- **Controls, all required.** The checkpoint, grid and foil identities match HL1's seals. The remap receipt is the line HL1's run printed. The right side is the same for every setting (relative difference at most 1e-12). In every real `pimple_step!` taken below, the first solve reproduces the iteration count and final residual of the frozen system with the same setting. The second pass of every setting, in new work spaces, gives the same iterations and residuals. The rule applied to the written tables gives the same choice. A failed control stops the study.
- **Diagnostic only.** Where the baseline misses, repeat it with a cap of 1,500 iterations, to separate slow from stagnant.

**Real steps.** Later solves inside a step may fail where the first does not. So take one real `pimple_step!` from the saved refined field with the baseline at all four sizes, and with the settings the rule below asks for. The frozen table is written before any real step on the refined field, and each real step is written as it ends. A step *clears* a size if none of its linear solves failed. Another rejection reason is recorded and does not count here.

**Choice of one candidate, by rule** (`choose` in `common.jl`).
1. A setting is eligible if it converges on every Lab system on which the baseline converges. Its Lab cost is reported and is no veto, because each grid may use its own preconditioner setting.
2. A setting reaches a size if its frozen solves converge there and at every smaller size. The baseline's level is the largest size it both reaches and clears, with all smaller ones.
3. From the largest size down to the baseline's level, take the eligible settings that reach the size, cheapest first by total frozen solve time up to it. The first one that clears the size in a real step is the candidate. At the baseline's own level a setting must also be at least 1.5 times cheaper than the baseline.
4. If there is no candidate the study stops. If the baseline's level is 0.0625 or more, the report says "stall not reproduced by Stage A" and gives no verdict on the settings.

## 4. Stage B · two short marches on the refined grid (`march.jl`, 240 s each)

Run the installed worker from HL1's refined checkpoint, `require_warm_start=true`, march cap 240 s. First the baseline settings, then the candidate. Everything else is HL1's `dense.toml`. The step counter restarts, so both arms take their first step without extrapolation and both start at the same saved step.

**PASS requires all of:**
- numerical time advanced per march second at least 3 times the baseline's;
- at least 25 accepted steps, and a median step after the first ten accepted steps of at least 0.02 and at least 3 times the baseline's (HL1's healthy Lab run, read from t = 5.28 at every length of 25 to 130 steps, never falls below 0.024);
- at most 0.05 linear failures per accepted step, and fewer per step than the baseline unless neither has any;
- finite loads, |flux_net| <= 1e-5 and mass_step_err_max <= 1e-8.

Both stages read a run only if it is the registered one: its solver source, foil, grid, inputs and every setting in its receipt must equal those of HL1's run on the same grid, except the four preconditioner settings, which must be the registered ones, the march cap and the output folder. Otherwise the reader stops.

HL1's own rate over steps 1200 to 1298, 8.98e-4 time units per second, is a second reading of the baseline. Both arms restart identically, so the restart cannot explain a ratio between them. If the restarted baseline runs more than twice as fast as HL1 did, the reading carries the flag HISTORY_DEPENDENT: HL1's stall then depended partly on its history, and the gain is claimed for this restart only.

## 5. Stage C · full runs, only after a Stage B PASS

1. **Lab control.** HL1's `lab.toml`, cold start, candidate settings, march cap 4,850 s (2 times HL1's 2,424 s). PASS requires HL1's numerical admission, |dCL| <= 1e-5 and |dCD| <= 1e-6 against HL1's Lab result. A miss stops before the refined run.
2. **Refined 14°.** HL1's `dense.toml`, cold start, candidate settings, march cap 15,000 s. This cap exceeds HL1's 7,200 s and is fixed here before any data. The step limit stays 3,500. No retry or extension. Stop it early through the worker's cancel file if its numerical time is below 10 when 3,600 s of march have passed. It then stays INCOMPLETE.

Score the refined run only if it passes HL1's numerical admission (`admit.jl`, `cfd_admit`, unchanged) and its grid hashes equal HL1's preflight. Then report, with HL1's frozen `metric.jl` and the same three grit curves, the lift error, the drag errors at angle and at equal lift, and the change from Lab to refined. HL1's flag applies unchanged: calculated drag moves by 2% or more, or a screening decision changes. An unscored run's loads are printed as diagnostic only. Also report, as description, October's settling check for both grids (A2 registration, 10.2): over the last 150 steps the range of each load, and its drift continued over the whole march, stay within 1e-4 of CL and 3e-4 of CD, relative. The two grids differ in wall, wake, surface and normal spacing together, so this measures practical grid sensitivity at one angle, not formal convergence.

## 6. Predictions, stated now

The baseline converges at 0.0071 (its level there), and misses at 0.0625 and 0.25. At 0.02 it is open. Settings at 0.95 to 0.99 converge at all four. Stage B PASSES. The refined run becomes STEADY in 5,000 to 12,000 s: October took 921 to 1,062 steps, but with today's inlet and relaxation HL1's Lab run took 2,083. INCOMPLETE is possible. The closest historical analogue of Lab to refined is A2's coarse to medium change, -2.07% in drag at 15°. So a drag change near the 2% flag is plausible, and refined drag stays more than 8% above the 80-grit curve at equal lift.

## 7. Limits and handling

- A result here concerns these two grids at 14°. It does not by itself justify a new public default. If the candidate also finishes the Lab grid in at most 1/1.25 of HL1's march time, propose that default to the user with the evidence.
- Outcomes are read by these rules. Deviations, failed attempts and my own errors are logged in `STUDY_LOG.md`. An infrastructure fault (not a solver outcome) permits one identical relaunch under the second name (`_r2`, for a march or for Stage A's folder `probe`), recorded in the log first.
- One GPU process at a time under the shared GPU lock. Four Julia threads and one BLAS thread. Processes are recorded in `pids.txt`.
