# Review of the separation correction (PB_SST_SEPARATION), branch `stall-correction`, uncommitted, base 165f034

27 December 2026, finished 17:05 Madrid. Processor only. Scripts, variants and logs: `TEMP_DELETEABLE/st1_review` (may be deleted). The worktree was not changed.

**Verdict: accept with changes.** Off is the old solver bit for bit, and the sensor (equations 11 to 13, 16) is right. But the limiter is not equation 15, so runs marked `griffin2026` are not yet the published model. Change that before S2 is judged.

Test case, unless stated otherwise: NLF(1)-0416, Re 4 million, turbulent from 0.01 chord, the study's mesh coarsened to 4,608 or 18,432 cells.

## Findings, most severe first

### 1. HIGH: the limiter is not equation 15 (`turbulence.jl:49`, `linsolve_coupled.jl:410`). Derived and tested
The paper decides *whether* the limiter acts with the unchanged a1 = 0.31, and uses the lower value only where it does:
`mu_t = rho k/omega if 0.31 omega > S F2, else a1' rho k/(S F2)`.
The code puts a1' into both places, `a1' k/max(a1' omega, S F2)`. The two differ for `0.275 < S F2/omega < 0.31`:

| S F2/omega | 0.27 | 0.28 | 0.29 | 0.30 | 0.3099 | 0.3101 |
|---|---|---|---|---|---|---|
| code / equation 15 | 1 | 0.982 | 0.948 | 0.917 | 0.888 | 1 |

- **Why the band matters:** a layer where production balances destruction has S/omega = 0.30, inside the band. There equation 15 changes nothing, and the code cuts the shear stress from 0.30 k to 0.275 k.
- **The authors' solver agrees with the paper's text:** Nalu-Wind, `src/ngp_algorithms/TurbViscSSTAlg.C`, master branch read today: `if (aOne*sdr <= sijMag*fTwo && lambda < threshold) tvisc = aOneApg*rho*tke/(sijMag*fTwo)`.
- **Effect at 12 degrees:**

| cells | plain | code | equation 15 |
|---|---|---|---|
| 4,608, lift | 1.6415 | 1.4915 | 1.4950 |
| 18,432, lift | 1.6838 | 1.5634 | 1.5714 |
| 18,432, drag | 0.02010 | 0.02448 | 0.02403 |

  The last equation 15 run stopped at the time limit with the residual at 1.6e-6 (goal 1e-6); its lift moved by 1e-4 in the last 40 steps. The difference is 0.5 % of the lift and 1.8 % of the drag, about 7 % of the correction's effect on lift. Not measured beyond the top.
- **Change:** in `sst_terms`, before D: `a1 = T(0.31)*w > S*F2 ? T(0.31) : a1`; in `_k_cpl_lim_cell!` compare with `SST_A1*w`. The cap of the omega production then follows by itself. Off stays bit for bit (tested).
- **The other side:** equation 15 makes mu_t jump by 11 % at S F2/omega = 0.31, where the present form is continuous. The present form is a fair model of its own, but must then not be called `griffin2026` or "as published" (`turbulence.jl:59-66`, `knobs.jl`).

### 2. MEDIUM: the abrupt change gives more than one settled answer at one angle. Tested
All of these met the full steady tolerances:

| case | start | lift | drag |
|---|---|---|---|
| 12 degrees, 4,608 cells | fresh, or from plain | 1.4915 | 0.03703 |
| 12 degrees, 4,608 cells | from an unsettled 13 degree state | 1.4504 | 0.03969 |
| same two states, plain model | | 1.6415 and 1.6415 | |
| same two states, width 0.4 | | 1.4656 and 1.4656 | |
| same two states, equation 15 | | 1.4950 and 1.4680 | |
| 10 degrees, 4,608 cells | fresh / plain / 12 degree state | 1.4079 / 1.4089 / 1.4042 | |
| 8 degrees, 4,608 cells | the same three | 1.2440 each | |
| 12 degrees, 18,432 cells | fresh / plain / separated state | 1.5634 / 1.5633 / 1.5611 | 0.02448 / 0.02448 / 0.02465 |

- Both 12 degree answers stay where they are when marched again. Their a1 differs in 49 cells. A gradual change merges them, so the switch is the cause. It belongs to the published model, not to this code.
- The spread at 12 degrees falls from 2.8 % to 0.15 % with one mesh refinement. Past the top it is unknown.
- A settled run is therefore not proof of *the* answer.

### 3. MEDIUM: the tests cannot tell the published model from this one, and miss most wiring faults (`pbcav_separation.jl`). Tested
The file passes 45 of 45 on the change **and** on the equation 15 variant. Planted faults:

| fault | testset that should see it | result |
|---|---|---|
| lowered a1 in the limiter's switch (finding 1) | the limiter's constant | missed |
| Jacobian keeps 0.31 | runs | missed (identical lift) |
| velocity taken from the other time level | runs | missed |
| sensor formed before the velocity gradients | runs | missed (identical lift) |
| width ignored in the kernel | the knob, runs | missed |
| first wall face left out of the direction search | the direction | missed |
| n_x and n_y exchanged | runs | caught, only because the drag did not rise |

- The no-wall NaN of finding 5 is what "the sensor on known flows" misses.
- In the 14 degree run the correction moves the lift by only 0.12 %, too little to test anything.
- "Off" is compared with a1 = 0.31, not with the old solver, so a fault common to both would pass. S0 covers this, outside the repository.
- **Add:** equation 15 at S F2/omega = 0.29 and 0.33; the kernel's a1 against a host evaluation of the formula in every cell, at levels 1 and 2 with different states in them, width 0 and 0.4; all cells in the direction test.

### 4. MEDIUM: steep angles do not settle, and those runs start from potential flow. Read from the study's results; cause partly tested
- On the design mesh 15, 16 and 17 degrees ended INCOMPLETE. The logs show the coarse start refused as unsettled for all three, so the fine mesh started from potential flow. The 14 degree run settled (1.450).
- The switching does not drive the swings: at 14 degrees and 4,608 cells the march also fails with widths 0.4 and 1.5, and with 0.275 in every cell. At 12 degrees, from the unsettled state, it failed in 100 s with a1 frozen. So **a gradual change should not be expected to make these runs settle**; it cures finding 2.
- **Suspected:** NACA 4412 at 13.87 degrees, Re 1.52 million (lift 1.301) had a refused coarse start and swung between 1.317 and 1.570 before it settled. Repeat it from a neighbouring settled angle before using it.

### 5. LOW: NaN without a wall when width > 0 (`turbulence.jl:76-79`). Tested
Wall distance Inf gives lambda = NaN and criterion = -Inf, and with a width a1 = NaN. `turb_update!` then refuses the state, so it is loud. The knob cannot reach it (free air always has a section); a direct `PBConfig` can. Change: return 0.31 unless both numbers are finite.

### 6. LOW: "a1 has no part" in the laminar layer is not exact (`turbulence.jl:63`). Derived and tested
`_k_sst_laminar!` clears mu_t and P_k, not P_omega, whose cap contains 1/a1 (up to 12.7 % more where it acts). With stations at 0.3 and 0.6, at 4 and 9 degrees, the state's bits change but lift and drag agree to every printed digit. Correct the comment.

### 7. LOW: the study's results do not record the correction
`judge_run.jl` neither prints `freeair_config_line` nor writes the setting into the result file; only the file name tells. In the app, `check_saved` (`lowspeed_ch_worker.jl`) does not compare the setting either, so a state could be continued under the other model unnoticed.

## The questions
1. **Equations 11 to 16.** Right: signs, clip, 3/4 power, Re from the velocity across n, lower a1 where lambda lies *below* the criterion. My own evaluation on 20,000 random states agrees to 2e-13. `n . grad u . n` is exactly d(u.n)/dn, since n does not turn along itself. Wrong: equation 15 (finding 1).
   *Laminar half:* may be left out. For runs turbulent from the nose the paper has gamma = 1, so nothing is lost. With free transition the paper blends the two criteria over the transition length and ours changes at the station. The laminar criterion (-0.0681) is the easier one to meet above Re_d of about 700, so the paper's correction can start earlier just behind transition. I did not measure that.
   *Other differences for S2, not in PLAN.md:* the paper's F1 includes F3; its stated inflow (for the transition runs) is the tunnel's turbulence (0.15 % here) with mu_t/mu = 1, ours 1 % and 10.
   *Inherited:* about half the cells where the sensor is on lie in the wake (454 of 859), where n points downstream. The authors' code does the same.
2. **Every place with a1.** mu_t, the omega cap and the Jacobian are consistent with each other. `sst_coefficients` keeps 0.31 but nothing in the solver calls it. The coarse start uses the same configuration. A restart forms a1 again before it is read. Flap and base faces are no-slip walls, so distance and direction see both sides. No place missed (by reading; no flap run made).
3. **Time level.** Sensor, gradients, k and omega come from the same `level`, 1 or 2; a1 is written before `_k_sst_cell!` and the Jacobian read it, in one queue. Nothing stale. By reading; the author's card log shows no cell with another a1 for the abrupt change.
4. **NaN.** Only finding 5. Cell centre on a wall, velocity zero and NaN velocity all give a1 = 0.31 or a finite value.
5. **Off.** Whole end states of base and change have the same SHA-256 at 12 and 14 degrees (4,608 cells). By reading, no other path changes the default. The new source signature makes the app refuse states saved by the older solver, as with any source change.
6. **Tests.** Finding 3.
7. **The abrupt change.** Findings 2 and 4. To measure on the design mesh, for each angle from 10 degrees to past the top:
   - march up and down in angle, each from the settled neighbour, and report both lifts; a gap is the model's own uncertainty;
   - repeat with width 0.4, and on the Fine mesh;
   - log the number of cells whose a1 changes per step: zero at a settled state, 6 to 150 in the swings here;
   - for unsettled angles, start from the last settled angle, not from potential flow.

## Not checked
The graphics card; blunt edges, Gurney flaps and predicted transition with the correction on; the time march with it on (I read its code only); NACA 4412; equation 15 or start dependence above 12 degrees on 18,432 cells or on the design mesh; the paper's figures against the results. Five processor runs took about three minutes instead of two.

---

# Second review: the fix (equation 15) and the app's option

27 December 2026, 17:14 to 17:55 Madrid. Processor only. Solver of `st1` (identical in `st2`), app of `st2`, both uncommitted and unchanged by me. Scripts and logs: `TEMP_DELETEABLE/st1_review2` (may be deleted).

**Verdict: accept.** The solver now has equations 15 and 16 in every place that uses a1 or mu_t, and off is still the old solver bit for bit. No way was found to mix a corrected and a standard flow without a record. Two points of medium weight are left, one in the page and one about the gradual change-over; neither concerns `griffin2026` in the solver.

## Findings, most severe first

### 1. MEDIUM: a corrected study, reopened in the page and run again, runs with the standard model (`app.js:3054-3108`, `914`, `3135`). Read, not run in a browser
The page has no name for `lowspeed_separation`: `applySavedRequestToForm` drops it and the run request is built without it. Line 3135 then records the restored form as the setup of the shown result, so the page treats the two as the same. The new result does name its model correctly ("fully turbulent k-omega SST-2003m"), so nothing is recorded wrongly, but nobody is told that the model changed.
**Change:** a control, or at least a note on opening, as line 3150 gives for the time march.

### 2. MEDIUM: with equation 15 a width no longer makes the change gradual, and no longer removes the second answer. Derived and tested
The width spreads a1' over lambda only. At S F2/omega = 0.31 mu_t still jumps by the factor a1'/0.31 (0.887 at full strength), whatever the width. **This corrects finding 2 of my first review:** "a gradual change merges them" held for the old limiter, which was continuous there.
NLF(1)-0416, 12 degrees, 4,608 cells, from the same two stored states, all settled to the full tolerances:

| width | lift from state A | lift from state B | apart |
|---|---|---|---|
| 0 (`griffin2026`) | 1.4950 | 1.4680 | 1.8 % |
| 0.4 | 1.4761 | 1.4827 | 0.45 % |
| 1.5 | 1.4978 | 1.4944 | 0.22 % |

PLAN.md keeps the width "so that a smooth change-over can be used"; it is not smooth any more. **Change:** say so at `turbulence.jl:66`, and do not count on the width as the way out of two answers. The mesh here is coarse; on the design mesh your two routes at NASA's point agree within 0.11 %.

### 3. LOW: three faults pass all 59 tests (`pbcav_separation.jl`). Tested
| my planted fault | failing tests of 59 |
|---|---|
| cap of the omega production keeps 0.31 | 1 |
| switch without F2 (0.31 omega > S) | 1 (only the 0.3099 case) |
| k production keeps the uncorrected mu_t | **0** |
| switch decided with the vorticity in place of the strain rate | **0** (every test flow of the switch is a pure shear, where they are equal) |
| coarse-mesh start runs the plain model | **0** (no test starts from the coarse mesh with the correction) |
| matrix switch at 0.275 | 0, and rightly: same lift, only the way there could differ |

**Add**, at S F2/omega = 0.33 and 0.6, for a shear (0, g, 0, 0) and a pure strain (0, g/2, g/2, 0): `nut = 0.275 k/(r w)`, `P = min(nut S2, 0.9 k w)`, `Pw = gamma P/nut`. I ran these: 12 of 12 hold on the code; with the k production fault 8 fail, with the vorticity fault 2.

### 4. LOW: the app's refusals are right, but the 69 tests cover only one of them
PLAN.md (17:14) cites `lowspeed_initial_flow.jl`, 69 of 69, for refusals at the request, at the job and in both workers. The file tests the request level, standard to corrected, and nothing else of this setting. I ran the rest with real workers (two steps each): sharp edge and C+H, standard to corrected and back, at the job level and in the worker: all 8 refused with "separation correction differs"; the 8 matching cases were accepted. **Add** the job level in both directions; it needs no worker.

### 5. LOW: `results/run.log` always says "exit 0" (`run2.sh:13`, `run_sweep.sh:5`, `run_fine.sh:8`, `run.sh:8`, `pic_run.sh:5`). Tested
In `echo "$(date ...) $n exit $?"` the `$?` is that of `date`. A failed batch looks finished. No FAILED or ERROR line is in the present logs, and `tests.sh` has the right order. **Change:** `e=$?` directly after `wait`.

### 6. LOW: two gaps in the study's own record
- `run_fine.sh:7` still calls `judge_run.jl`, which does not write the correction's numbers. Use `case_run.jl` before S4.
- `table.jl` takes the model from the file name and does not compare it with `sst_separation` in the file.

### 7. LOW: `apps/airfoil_web/README.md` describes `lowspeed_transition` but not `lowspeed_separation`

## The questions
**(a) Equations 15 and 16 everywhere: yes.**
- `sst_terms` against my own formulas on 200,000 random states (81,254 with the limiter acting, 80,393 at the production cap, a1' from 0.05 to 0.31): mu_t, P_k and P_omega agree to 3e-14.
- NLF(1)-0416, 12 degrees, 4,608 cells: the end state has the same SHA-256 prefix (`99b70c28709cf771`, lift 1.49502, 183 steps) as my own equation 15 variant of the first review.
- Matrix: `linsolve_coupled.jl` is main's; its switch `S F2 > 0.31 omega` is that of equation 15, and -mu_t dS/S holds for either a1. Derived, no finite-difference test.
- Coarse meshes: same configuration and same kernels; a start from 960 cells gives another lift with the correction (1.1553) than without (1.1558).
- Without a wall: a1 = 0.31 with widths 0 and 0.4, state accepted.

**(b) Off: yes, bit for bit.** Same SHA-256 prefix of the end state on main and on the change in eight runs: sharp edge at 12 and 14 degrees (to the steady stop), blunt edge, lower flap, flap with the time march, sharp edge with the time march, predicted transition, start from the coarse mesh (8 to 40 steps each).

**(c) Unrecorded mixing: none found.**
- Native restart compares every setting and the solver's source.
- Both workers compare the setting and the source before a warm start and before a sweep's trend start; the request and the job level do so too (finding 4).
- The workers build their settings from the input file only, so a variable in the shell cannot switch the model.
- A corrected result names itself in the notes, the `turbulence` text and the configuration line.
- The compiled solver is compared with its sources on disk when it is loaded, so the old limiter cannot run in place of the new one (by reading).
- `results/runs` holds no corrected run of the old limiter; the earlier ones are in `both_places`.

**(d) The tests pin equation 15's mu_t: yes.** The old limiter, a switch at the lowered a1 and a switch without F2 all fail. They do not pin what follows from it for the k production, nor strain against vorticity (finding 3).

**How much the fix matters:** my 0.5 % was for 12 degrees. From the study's files, old limiter to equation 15 on the design mesh: NLF(1)-0416 at 12 degrees 1.5765 to 1.5819 (+0.3 %), at 14 degrees 1.4500 to 1.5307 (+5.6 %); NASA's point 1.301 to 1.368 (+5 %).

## Not checked
The graphics card; the page in a browser; settled runs with the correction on a blunt edge, with a flap or with predicted transition (two worker steps only on C+H); two answers with equation 15 on 18,432 cells or on the design mesh; the matrix by finite differences.
