# HL2 · Independent review of the plan and its code, before data

23 December 2026, second issue, about 08:58 Madrid. It replaces the issue of 08:51 and keeps its finding numbers. The study changed while I reviewed it, and the author acted on the first issue meanwhile. This issue covers these versions (md5):

- `PLAN.md` 44d56178, `common.jl` 987fe8ac, `choose_test.jl` d8ebf380, `probe.jl` 3a2d1720, `march.jl` 0bf4bf04
- `read.jl` c4bbd090, `read_c.jl` b5a179f8, `read_test.jl` 274f3890, `register.jl` 67a3117e, `run.sh` 22bb6233

I read code, logs and tables only. I did not run the solver, the GPU, `probe.jl` or `march.jl`, and I opened no saved field. I ran one toy Julia snippet, with no study file, for finding 14.

## Verdict: ACCEPT WITH CHANGES

The three MAJOR findings of the first issue are closed in these versions. Six MINOR changes remain (9, 13, 14, 16, 17, 18). Make them before registration, because the files cannot change afterwards, then run the tests and the smoke check again. No further review is needed if only these lines change.

## MAJOR, all closed

**1. Stage B did not test whether Stage C is affordable.** At 3 times HL1's rate a candidate could pass and still cover only 29 of the 183.8 time units that the Lab run needed. *Closed:* `PLAN.md` lines 40 to 44 and 51, `stage_b` and its tests now require 25 accepted steps, a last-ten median of 0.02 and at most 0.05 linear failures per step. The refined cap is 15,000 s, against about 11,600 s for 2,083 steps at October's 5.55 s. The early stop is safe: HL1's Lab run had passed t = 10 by step 200, and 3,600 s allows about 650 steps.

**2. The first outer solve was not shown to represent the solves that failed.** *Closed:* `realstep` and `choose` take real steps, and the first solve of each must reproduce the frozen one. On the smoke mesh the first solve is the hardest (16 iterations, then 6 or 7), which supports the frozen test. The refined grid may differ, and the real steps will show it.

**3. The Lab conditions could reject the right setting.** *Closed:* eligibility needs convergence only where the baseline converges, Lab cost is reported without a veto, and the Lab cap is 4,850 s.

## MINOR, still open

**9. Registration scope.** `register.jl` line 9. The list omits `src/server.jl` and `src/engineering/fidelity.jl`. HL1's admission calls `AirfoilWeb.SectionFidelity.check_pressure` through them, so a change there could alter a flag. *Change:* add both.

**13. The readers never check which settings a run used.** `read.jl` `warm_ok`; `read_c.jl` line 6. They check the warm start, the cell count and the grid, but not the preconditioner. *Change:* compare `PB_CPL_AU`, `PB_CPL_RESTART`, `PB_CPL_SWEEPS` and `PB_CPL_VCYCLES` in `knob_receipt` with the baseline for `b_base` and with `candidate.toml` for the other three jobs. For Stage C, also check foil, incidence, commit, inlet turbulence, tolerances and this study's caps, as HL1's `admit_new` did. `cfd_admit` alone does not cover them.

**14. The command path of `read.jl` is untested and depends on a language detail.** `read.jl`, its last block. The tests include the file, so its last block never runs.
- Julia 1.13.2 keeps the old world age inside one top-level `if`. In my toy test, reading a constant that an `include` in the same block had defined gave a warning that it will become an error. Calling a function defined that way gave a `MethodError`.
- `read_c` works there only because `const JOB` stands between the include and the call.

*Change:* use separate top-level statements, as HL1's `reader.jl` does, and take the server path from `LABSRC`. Exercise the command path once before registration.

**16. The final comparison uses less than HL1's metric.** `read_c.jl` lines 13, 14, 27 and 28.
- HL1's `difference()` also raises its flag when the screening decision changes, and gives the change in percentage points. Here only the 2% part is reproduced. *Change:* call it, or say in `PLAN.md` line 53 that only the 2% part is used.
- The worker writes a non-finite load as text, so the Lab branch would stop with an error instead of printing FAIL. *Change:* subtract only when the flags are empty.

**17. The settling line is not October's rule, and this is partly my fault.** `PLAN.md` line 53; `read.jl` `settled`. My first issue quoted the rule loosely.
- October's section 10.2 uses relative limits: 1e-4 of CL and 3e-4 of CD. The code uses 3e-4 as an absolute CD, which is 1.6% of the drag and about 55 times too loose.
- October also limits the drift, and its range is maximum minus minimum.

*Change:* over the last N = 150 steps, for each load X with E = 1e-4 |CL| or 3e-4 CD, require max(X) - min(X) <= E and |X(n) - X(n-N)| t(n)/(t(n) - t(n-N)) <= E, with at least 151 steps. HL1's Lab run still passes by a wide margin.

**18. A failed real step would lose Stage A's tables.** `probe.jl` `report`, lines 154 to 172. `choose` takes the real steps before `probe.csv` is written, so a failed control there leaves only the log. *Change:* write `probe.csv` before calling `choose`, and `steps.csv` row by row.

## MINOR, closed

- **4** saved step 0.0071. **5** November's true-residual test and the 15° incidence. **6** VOID replaced by the HISTORY_DEPENDENT flag. **7** gate digests compared and the candidate chosen again from the tables. **8** second names for a relaunch. **11** drag prediction restated from -2.07%. **12** `control` column.
- **10** Stage C reader tested on HL1's sealed runs (`readtest3.out`): the Lab run gives dCL = dCD = 0, no flags and HL1's published errors on all three grit curves. HL1's refined run is excluded, as it must be.
- **15** With fewer than ten baseline steps the "3 times" step test was satisfied by zero. The 0.02 floor now covers it.

## The readers and the timing

- **Section 4.** `stage_b` implements every condition as written. The rate uses the full march time and includes compilation in both arms. The linear failures come from the result's own tally, which covers the whole march. `hl1rate` gives 8.98e-4, my own figure.
- **Section 5.** `read_c` uses HL1's `cfd_admit`, `check_grids`, `meshkeys` (generated and remapped hashes), `curves` and `compareforce` as HL1's reader did. A refined run with any flag gets no score. The Lab limits are as planned.
- **Timing.** Two solves per system with exactly equal iterations and residuals is a good control. The baseline gets four timed solves against two for the others, which is conservative for the 1.5 times rule. In smoke6 the other settings with one sweep and one V-cycle at 0.05 differ by about 12% per iteration, well inside 1.5 times. No change is needed.
- **`choose`.** It follows `PLAN.md` lines 30 to 34, and `choosetest3.out` passes 14 of 14.

## The graph hazard raised during the review

- **The reasoning is right, and the cause remains an inference.** `cpl_precond!` keys its graph by `objectid` of the hierarchy, which can repeat after collection. A match replays kernels on freed arrays. The odd counts (18 against 16, and 23 against 21) fit this.
- **There was a second, certain fault of the same kind.** The old code made a new `bc` per step size, and the key of the operator graph J contains no `bc`.
- **The fix covers both.** Every system has its own `bc`, work space and graphs. In smoke3 to smoke6 every baseline solve at 0.05 gives 16 iterations and 2.8581e7.
- **The installed march is not exposed.** With `mg_update = :refresh` the hierarchy is built once and updated in place, and the worker holds one constant `bc`. HL1's runs are not in doubt on this account.
- **`mg_update = :build` with graphs on would be exposed.** No free-air knob selects it. Worth a separate note for the solver.

## Checked and found correct

- **History.** 165 of 166 rejections, 127,232 cells, `PB_CPL_AU=0.99` with 0.95 as fallback, 921 and 1,062 steps, 5,096 and 5,894 s, the knob text, and 0.8 in both HL1 files. The hypothesis is worded as one.
- **Probe fidelity.** `firstsystem!` matches `_pimple_step!` and the first pass of `coupled_outer!` in order, levels and arguments.
- **What the settings can change.** None of the four enters the right side, J, the row weights or the goal. The one route into J, `kref`, is zero because the outlet fixes pressure.
- **Lab control at 14.5°.** The worker keeps the saved step, field and circulation for a change below 1.5°, as the probe does. The plan now states this limit.
- **Achievability.** From 0.0071, 25 accepted steps without rejection reach 0.25 in about 140 s. The Lab tolerances are safe: 50 steps before its stop, HL1's Lab run was within 2.2e-10 in CL and 3.9e-11 in CD of its final values.
- **`march.jl`.** Cases, caps, knobs, warm start, gates and cancel file are as planned. All worker output goes to the job's own folder. I found no write path into HL1's folder.

## Reading the final comparison

- One pair of grids at one angle, differing in several spacings, gives practical sensitivity only. The plan says this.
- An INCOMPLETE refined run stays unscored, however settled its loads look. Label its printed CL and CD as diagnostic.

# Delta review

23 December 2026, about 09:11 Madrid. It covers the final versions, checked on disk at 09:10 (md5):

- `PLAN.md` 494605fd, `common.jl` 250cd130, `choose_test.jl` 8ea98da8, `probe.jl` 04261e6c, `march.jl` 84b5b909
- `read.jl` f62ce86b, `read_lib.jl` efb34e19, `read_c.jl` b224fbb0, `read_test.jl` 81e70615, `register.jl` 5c0c21e9, `run.sh` 22bb6233

## Verdict: ACCEPT

These files may be registered as they stand. I found nothing left that could change a decision, lose data or misread a run. The six findings that were open in the second issue are closed, and so are the three points below that I raised after it.

## Corrections to my second issue

- **Finding 1, the step floor.** I accepted a last-ten median of 0.02. That was wrong: HL1's healthy Lab run falls below it at 42 of 106 march lengths. The registered form takes the median after the first ten accepted steps. I recomputed it from HL1's Lab history: the lowest value is 0.0242, at 125 steps, and none is below 0.02.
- **Timing.** I wrote that no change was needed. `smoke7.out` then showed one setting almost three times too slow. Every setting now has a second pass in reverse order. In `smoke8.out` that pass corrected a setting that was 1.5 times too slow in the first one.
- **Finding 18.** Writing `probe.csv` early would have blocked the permitted relaunch. Separate folders `probe/` and `probe_r2/` solve this.

## What I checked

- **Stage A.** The warm-up covers every size, the frozen table is written before any real step on the refined field, and each real step is written as it ends. The rule is applied again to the written tables, by the probe, by `march.jl` and by the readers. The exact-repeat control should also hold on the refined grid: the solver source uses no atomic operations and its dot products have a fixed order.
- **`common.jl` and `march.jl`, moved code.** `JOBS`, `attempt`, `candidate` and the gates do what the plan says. The digest keys written by the readers are the ones the gates compare. A relaunch needs its log entry, and `STUDY_LOG.md` holds no such entry now.
- **March smoke runs.** I compared the results myself. The warm and cold receipts differ only in the output folder. Against HL1's refined run, the warm receipt differs only in the preconditioner, mesh, step-limit, cap and folder entries. So `registered_only` should accept a correct registered run, and it does not depend on a warm or cold start. The smoke files stay under `TEMP_DELETEABLE`.
- **Readers.** `differences` covers 19 result keys and the whole receipt. `settled` is October's rule. `difference()` is HL1's own. A run that blew up reads FAIL. `read.jl check` exercises the command path as far as it can go without data.
- **Achievability of Stage B.** The smoke marches spent about 26 to 30 s of their time mostly on compilation, so about 210 s remain. That allows 25 steps at up to 8.4 s each. HL1's iteration cost and its Lab run's iterations per step suggest about 5 s. A setting slower than 8.4 s could not finish 2,083 steps in 15,000 s either.
- **Registration.** The list now holds every file that decides an admission or a score. `common/FieldSnapshots.jl` is not in it, but it writes display files only.

## Handling notes, no file change

- Give `run.sh` the same job name as the march, for example `run.sh c_lab march.jl c_lab <digest>`. The Stage C reader looks for `<job>.out`.
- The early stop of the refined run is a manual action: create `c_dense.cancel` if t < 10 after 3,600 s of march. The worker then reports STOPPED, which the reader excludes just as it excludes INCOMPLETE.
- This file is on the registered list, so register after this section and do not edit it afterwards.

I ran no Julia for this section. Between the second issue and this one I ran `read.jl lab` once with a dummy digest; it stopped at the missing registration, opened no saved field and wrote nothing.
