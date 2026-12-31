# HL2 · Study log

All times are Madrid, 23 December 2026. Process records are in `pids.txt`.

## Before registration (no HL1 field used, no HL2 data)

- **08:41 to 08:57.** Plan, code, synthetic tests and seven smoke runs of the probe on the app's 3,840-cell mesh.
- **My errors found by these checks, all fixed before data:**
  - `smoke1`: the same system took 18 and then 16 iterations. The probe replaced the hierarchy and the boundary set inside one work space, so captured GPU graphs could be replayed on old arrays. Every system now has its own. The cause is an inference; the fix is confirmed by exact repeats.
  - `readtest1`: linear failures were counted twice.
  - `choosetest2`: the "stall not reproduced" rule was ambiguous.
- **Independent review** (`PLAN_REVIEW.md`): ACCEPT WITH CHANGES, three MAJOR and fifteen MINOR findings, all accepted.
- **09:04 to 09:08.** After the second issue: `choosetest4`, `readtest4`, `readcheck1`, `smoke8`, `marchsmoke1`, `marchsmoke2`, all exit 0. Then `readtest5` with one stronger test, exit 0.
  - The old Stage B step floor (last ten steps) would have failed HL1's healthy Lab run at 42 of 106 march lengths. The reviewer found it. The registered form (after the first ten steps) fails it at none; the lowest median is 0.0242.
  - The hand-over from `march.jl` to the installed worker had never been run. It now has a cold and a warm smoke run.
- **09:11.** The reviewer accepted the final versions (Delta review). Registered: 77 files, digest `c108f523…`, see `REGISTRATION.md`.

## Stage A
- **`probe1`, 09:11 to 09:20, exit 0.** All controls passed: remap receipts, equal right sides, 60 repeats with identical iterations (time ratios 0.994 to 1.005), and the first solve of all six real steps.
- **Reading by the rule: CANDIDATE 0.99 / 120 / 1 / 1 at step 0.0625. The baseline's level is 0:** its real step fails even at the saved step 0.00707, on the fourth solve (280, 88, 296, 300 iterations).
- **The baseline stagnates.** At 0.02, 0.0625 and 0.25 its residual after 1,500 iterations equals the one after 300.
- **Refined grid, frozen solves.** At 0.0625 only 0.99/120 (232 iterations) and 0.95/60 (228) converge. At 0.25 none does; 0.95/60 comes closest (0.16 |r0|).
- **Against my predictions.** Right: the baseline misses at 0.0625 and 0.25, and its first solve converges at 0.0071. Wrong: settings from 0.95 to 0.99 do not all converge at all four sizes, and the restart length matters as much as `cpl_au`.
- **Limit found.** No setting, the baseline included, converges on the Lab systems at 14.5 deg, so the Lab eligibility condition excluded nothing. Stage A says nothing about harm to the Lab grid; only the Stage C control does.
- **Watch in Stage B.** The candidate's real step at 0.0625 took 9 solves, 1,176 iterations and 13.5 s. At that cost 25 accepted steps would not fit into 240 s. The rule stays as registered.

## Stage B
- **`b_base` 09:21 to 09:26, `b_cand` 09:26 to 09:31, `readb` 09:32, all exit 0. STAGE B PASS**, no unmet condition, no HISTORY_DEPENDENT flag.
  - Baseline: 45 accepted steps, time 0.2140 in 240.7 s, 6 linear failures, median step after the first ten 0.0047. Its rate is 0.990 of HL1's own last steps, so the restart did not change the stall.
  - Candidate: 37 accepted steps, time 4.5991 in 244.0 s, no rejection of any kind, median step after the first ten 0.226. Rate 21.2 times the baseline's.
- **What Stage A did not foresee.** The candidate reached the full step of 0.25 at step 25 and kept it, although its frozen solve at 0.25 from HL1's saved field had failed. The field had moved on by then. The frozen systems describe the saved field only.
- **Cost warning for the refined run, stated before it.** At a step of 0.25 the candidate used about 1,340 to 1,580 iterations per step. If that did not fall, 15,000 s would allow roughly 1,700 steps, fewer than the 2,083 of HL1's Lab run and more than October's 921 and 1,062.

## Stage C
- **`c_lab` 09:32 to 10:01, `readlab` 10:02, both exit 0. LAB CONTROL PASS.** STEADY in 837 steps and 1,674 s, no admission flag. Against HL1's Lab run: dCL 2.0e-10, dCD -6.3e-11, 837 steps against 2,083, march time ratio 0.691 (1.45 times faster). Rejections 3 against 259. This meets the registered condition (at most 1/1.25) for proposing the setting as a default to the user, on this grid and angle.
- **Deviation, written 10:02 before `c_dense` starts.** The worker prints no numerical time while it runs; `loads_history.csv` appears only at the end. The reviewer and I both missed that the early-stop rule (t < 10 at 3,600 s of march) cannot be read directly. I apply it as follows:
  - stop if 0.25 x accepted steps < 10, because t is then certainly below 10;
  - otherwise estimate t by comparing CL and CD with the histories of `c_lab` and HL1, which start from the same Kutta start, and stop only if the estimate is clearly below 10;
  - after the run, read the true t at 3,600 s from the history and the progress lines, and report it.
  The rule only saves machine time. It cannot turn an unsettled run into a scored one, because the score needs HL1's admission.
- **3,600 s check of `c_dense`, read 11:04.** The progress line at step 625 gives 3,614 s of march; the history gives step 620 t 146.418; step 622 t 146.918; step 625 t 147.668;  so the numerical time at 3,600 s was far above 10. The run continues, as registered.
- **`c_dense` ended 11:09:23, exit 0, STEADY; `readdense` 11:23:42 to 11:24:03, exit 0: REFINED SCORED.** The reading waited at the thread gate from 11:09 because the steady-solver study's CPU workers were running and were not recorded in the form the gate reads. No effect on the data. Written up in `READING.md`.
