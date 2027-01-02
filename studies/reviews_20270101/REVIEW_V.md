# Review V: two new validation pages and two small commits of 2 January 2027

Written 2027-01-02, begun 17:38, saved after 17:46 (machine clock, Madrid zone). Reviewer V; no part in the work. Object: git branch `validation-folder`, commits c119a98, 3d9c00e, dd073d6, 34c683b, read in `TEMP_DELETEABLE/vp1`. Scripts and printed output: folder `V` beside this file. No flow solver was run, nothing outside `V` and this report was changed.

## Verdicts

| Object | Verdict |
|---|---|
| `Validation/transonic/rae2822_case9`, part added in c119a98 | **ACCEPT WITH CHANGES** (findings 1 to 4 before it goes public) |
| `Validation/hydrofoil_and_cavitation/naca66209_langley_free_transition` (3d9c00e) | **ACCEPT WITH CHANGES** (findings 5 and 6 before it goes public) |
| dd073d6, recipes run from nothing | ACCEPT WITH CHANGES (finding 8, one sentence) |
| 34c683b, how good the Fine mesh is | ACCEPT WITH CHANGES (finding 7) |

The numbers are sound: every figure I recomputed from the raw files came out the same. The faults are in what the text concludes from them and in what it leaves out.

---

## Page 1: RAE 2822, Case 9

Background for a new reader: the page compares our transonic solver with a wind-tunnel test of 1979 (AGARD AR-138). The new part asks how much of the difference could come from our mesh (three meshes, each twice as fine as the last) and how much from not knowing the tunnel's true angle and Mach number (the "band": 0.1 degree, and Mach 0.734 or 0.730).

### What I recomputed (`V/v1_transonic`, `V/v2_loads`, `V/v8_band`)

| Claim | Author | Mine | |
|---|---|---|---|
| The coarser meshes are the finest with every 2nd and 4th line kept, in both directions, wall, nose, edge, wake and outer field | yes | yes; nose cells 2.33e-4, 4.66e-4, 9.37e-4; first cell 1.41e-6, 2.90e-6, 6.14e-6; growth 1.057, 1.117, 1.248; the run used exactly this mesh | reproduced |
| Lift on 49,152 / 196,608 / 786,432 cells | 0.787012 / 0.790616 / 0.790878 | the same | reproduced |
| Drag | 0.017049 / 0.017230 / 0.017301 | the same | reproduced |
| Moment | -0.087925 / -0.088672 / -0.088760 | the same | reproduced |
| Shock | 0.57815 / 0.58065 / 0.58105 | the same | reproduced |
| Order of accuracy: lift, drag, shock | 3.78, 1.35, 2.65 | 3.78, 1.35, 2.65 | reproduced |
| Mesh error, finest: drag 0.33 %, shock 0.0002, lift 1.5 % by the three-times rule | | the same | reproduced |
| Mesh error, middle: drag 1.0 %, shock 0.0007 | | the same | reproduced |
| Band: lift 1.9 %, drag 11.4 %, shock 0.020, moment 0.0024 | | the same sizes (signs: finding 1) | reproduced |
| Other turbulence model: +2.8 %, +3.7 %, +0.005, -0.0045 | | the same | reproduced, but see findings 2 and 3 |
| Angle correction by the report's formula 2.78 degrees; corrected lift 0.786, moment -0.0948 | | 2.783, 0.7861, -0.0948; formula and constants checked on the image of page A6-6 | reproduced |

**Were the limits set before the runs?** Yes. `PLAN.md` was committed in the private repository at 08:39 (64ea5583), the first run began at 11:47. The rules are unchanged since; only the log was added. They were applied as written, and the failure for the lift is told on the page.

**Did the three runs settle?** Yes, by the solver's own test on all three meshes.

### Findings

**1. The shock is not inside the band: the band moves it the wrong way (misleading statement, the most serious).** `README.md` lines 63, 67 and 70. The page says that lift, drag and shock "differ from the tunnel by less than the third column: closer than that this case cannot judge a program". For the shock the third column is 0.020 chord, without a sign. Nearly all of it comes from lowering the Mach number from 0.734 to 0.730, and that moves our shock *forward*, from 0.581 to 0.561, **away** from the tunnel's 0.597. Over the whole band (0.1 degree either way, both Mach numbers) our shock can stand between 0.558 and 0.584. The tunnel's 0.597 lies 0.013 beyond the far end.
- So the unknown flow does not explain the shock. At the Mach number the report prints the disagreement doubles to 0.036 chord, more than the page's own limit of 0.03.
- The reading error of the tunnel's shock (half a tap distance, 0.0125, in the plan but not on the page) just reaches the far corner of the band, no more.
- The same holds for the moment: Mach 0.730 takes it 0.0024 *further* from the tunnel. Lift and drag really are inside.
- The plan's rule compares sizes only, so the rule was followed; the rule cannot see a direction, and the sentence drawn from it is wrong. The commit message repeats it.
- *Needed:* give the signs, say that only lift and drag are covered, and that the forward shock remains a difference of ours.

**2. "The model is the likely cause" of the moment is a guess, and the page does not say on how little it rests** (misleading). Line 70. The only evidence is one run with the other turbulence model (Spalart-Allmaras):
- **That run did not meet the solver's own test for a settled flow.** `results/band_sa/summary.toml`: `loads_settled = false`, `loads_stable = false`, 600 steps, the limit. Neither the page, nor `band.csv`, nor the plan's log says so. In fairness: over the last 100 steps its lift moves by 4e-5 and its drag by 5e-6, so the number itself will hardly change, and it passes the plan's second test if the step between its own two meshes is the measure.
- **Its mesh error is unknown and may be larger than the effect.** It has two meshes only. Between them its moment moves by 0.0027 (SST: 0.0007). On the coarse mesh the other model gives 0.0026 more moment, on the middle one 0.0045. Three times the largest mesh difference, the plan's rule when no order is known, is 0.0080, more than the 0.0045 itself.
- **The other model makes the rest worse:** lift +3.4 % against the corrected tunnel value (SST +0.6 %), drag +6.4 % (SST +3.0 %). The page does not say this beside the conclusion.
- What does hold: the mesh of the SST runs is not the reason (even the three-times rule gives only 0.0025), and the moment does not depend on the angle (0.00001 for 0.1 degree).
- *Needed:* "the other model, in one run that did not fully settle, on two meshes, lies nearer in moment and further off in lift and drag; the cause is open".

**3. The reason for "0.1 degree" and the runs behind it are missing from the public page** (rule 1 of the specification).
- The plan derives 0.1 degree from the report: 8 % of the main constant (0.04 degrees) plus the change of that constant carried on from Mach 0.725 to 0.730 (0.06). I get 0.037 and 0.05 to 0.06, so the width is justified. The page gives no reason at all.
- The second part has one direction only (the correction becomes *smaller*, the true angle larger): about -0.04 to +0.10 degrees would be the honest band. That does not change finding 1.
- The two runs at 2.69 and 2.89 degrees are not in `results/band.csv`. The third column cannot be worked out from the public files.

**4. Smaller points**
- The finest mesh misses the plan's own limit for the lift too (rule T4: 1.5 % against 0.5 %). The page reports only the miss of the middle mesh.
- The total drag hides a part that does not converge well: friction drag 0.005355, 0.005417, 0.005461, order 0.5. By the plan's rule its uncertainty is 0.00032, which is 1.8 % of the total drag, against the 0.3 % quoted. The numbers stand in `mesh_check.csv`, the text is silent.
- Lift and moment shrink equally oddly (orders 3.8 and 3.1). For the lift the page refuses an estimate (1.5 %), for the moment it quotes "less than 0.0001". By the letter of the plan this is right (T2 names lift and drag only); a reader should be told.
- 11.4 % for the drag is relative to our value, the neighbouring columns to the tunnel's (that would be 11.7 %).
- `case.toml` line 13 still says `reviewed = true`, although the page says the new part was not reviewed.
- `setup/mesh_family.sh` runs the public driver directly. The moment and shock of the two coarser meshes came from a private wrapper (`levels.jl`) that writes the wall data of every mesh, so that part of the table cannot be repeated with the public commands. I concluded this from the scripts and did not run them.

---

## Page 2: NACA 66-209 in the Langley tunnel

### What I recomputed (`V/v3` to `V/v6`, `V/v9`, `V/v10`)

| Claim | Author | Mine | |
|---|---|---|---|
| The points are smooth surface, Re 3 million (circles), test 810 | yes | yes, by the legend on the page image | confirmed |
| Points near our lifts | 0.442/0.00697, 0.547/0.00762, 0.625/0.00811, 0.728/0.00912 | 0.441/0.00696, 0.544/0.00759, 0.625/0.00810, 0.731/0.00908 | agree within the stated reading error |
| Section ordinates against page S77 | | 12 stations within 0.00004 chord, nose radius 0.0050 to 0.0052 (printed 0.0053); the file holds the same points as the one the runs used | confirmed |
| 4 degrees, transition predicted, at equal lift | 0.00886 against 0.00797, +11.1 % | +11.1 %; with my points +11.2 % | reproduced |
| Turbulent from the nose, 2, 4, 5 degrees | +61.0, +19.5, +12.4 % | 4 and 5 degrees +19.6, +13.2 % with my points; 2 degrees worked out by hand from the page's points, the same | reproduced |
| 5 degrees: 14 passes, drag 0.0147 to 0.0172 | | the same in `n209_5.out` | reproduced |

**The direct questions.** The 5-degree failure is told plainly, in the headline, the text and the figure. No unsettled run is quoted as a result. The expectation of 6 % was written before the runs (`run.sh`, 19:57, first run 20:00). Drag at equal lift is the usual and fair way to compare, but see finding 5.

### Findings

**5. The lift at a given angle fails the common limit, and the page does not mention it** (misleading by omission). The lift curve is printed on the same page of the report as the drag (`z-472.png` is a cut from it, `a-472.png` shows both). My reading, error about 0.01:

| Angle | Tunnel | Ours | Difference |
|---:|---:|---:|---:|
| 0 | 0.128 | 0.165 | +0.037 |
| 2 | 0.350 | 0.389 | +11 % |
| 4 | 0.557 | 0.603 (transition predicted) | +8 % |
| 4 | 0.557 | 0.611 (turbulent) | +10 % |
| 5 | 0.627 | 0.720 (turbulent) | +15 % |

- The common limit is 5 %. The tunnel reaches our lift at about 4.7 degrees, not 4. At the tunnel's own 4 degrees our drag is 15 % too high, not 11 %. Equal lift is the kinder of the two comparisons, and the reader is not told that there is another.
- The sister page of the panel method says openly "Lift at a given angle is in the report but was not read and is not compared", and that points hidden by other curves were left out (three circles at lifts of about 0.01, 0.11 and 0.24). This page says neither.
- *Needed:* add the lift rows, or at least that sentence with the size of the gap.

**6. The weakness blamed for 5 degrees also sits in the 4-degree result, and it is our own setting** (misleading). Lines 35 and 36. The page says "the solver lets the turbulence grow over the next 0.06 chord, which is too slow to close the bubble".
- The 0.06 is the key `trip_ramp=0.06` in `setup/run.sh`. The solver's default is 0.02 (`solvers/hydrofoil/run_case.jl` line 232). The page presents it as a property of the solver; no shorter ramp was tried.
- The explanation itself is supported. I read the wall friction from the stored flows (`V/v6_bubble.txt`): at 5 degrees with transition at 0.0056 the flow runs backwards from 0.003 to 0.100 chord.
- **But at 4 degrees the same happens:** backward flow from 0.0056 to 0.049 chord, closing when the ramp, which ends at 0.066, is three quarters done. Turbulent from the nose there is none. The tunnel's bubble is, in the page's own words, "short". So the one judged number of this page (+11.1 %) contains a separated zone whose length follows our setting. The page does not say so.
- *Needed:* name the setting, say that the 4-degree flow has such a zone, and do not advise against the solver (line 36) on this ground until 0.02 has been tried.

**Smaller points**
- "Just outside the limit of 10 %": the reading error alone is worth about 1.4 points (drag) and 0.9 (lift). The miss, 1.1 points, is smaller than that; the page should say so.
- Line 37, "no fault of the turbulence model": nothing on the page tests this.
- With the transition model both sides turn turbulent by *laminar separation*, never by the e^N amplification (`n209_4.out`, all 12 passes). "e^N rule with N = 9" on line 16 suggests otherwise; N plays no part in the judged number.
- At 0 degrees, turbulent from the nose, our drag is 0.0085 against the tunnel's 0.0035. It stands in `loads.csv` and the figure, not in the table or text, which begin at 2 degrees (+61 %).
- Mach 0.15 in ours; the report does not give the tunnel's. The panel page says so, this one does not.
- No mesh check: told plainly on the page.

---

## 34c683b: how good the Fine mesh is

Recomputed from the `CASE` lines of the logs (`V/v7_fine`). Lift within 0.11 %, turbulent +0.14 to +0.93 %, laminar +1.00, +2.05 and +2.86 %, S805 at 6 degrees lift -6.0 %: **all reproduced.** The S805 exception is stated fairly.

**7. The text says more than the eight flows show** (misleading, moderate).
- **Five of thirteen flows were left out without a word** (`apps/airfoil_web/README.md` lines 482 to 488). Their finest mesh did not settle, which is a good reason, but "eight flows" hides that the finest mesh failed on 5 of 13. They include the only one with a flap (lift +2.9 %, and there Fine itself did not settle) and the two nearest the largest lift (lift -0.3 and -0.6 %).
- **The comparison mesh has an error of its own.** On the one laminar flow that was also run on a still finer mesh (NLF(1)-0416, 4 degrees, transition held), Fine is 2.2 % above the mesh 1.5 times finer, 2.8 % above the next one, and the study's own estimate of the limit gives 3.3 % (`PLAN.md` line 131). The README names the comparison mesh. The help text (`workflow_help.js` line 23) does not: "its drag is still up to 1 % too high, up to 3 % on laminar sections" reads as the whole error, and is too low.
- **"Too high" is not general for turbulent flow.** Three more turbulent flows of the same study (hydrofoil C97, conditions 2, 3, 5) have Fine 0.1 % *below* the finer mesh, and condition 3 is 0.3 % below the finest. They are not among the eight and not mentioned.

## dd073d6: recipes run from nothing

Every quoted number has its source on disk: I compared the `DONE` lines of the four `*_from_nothing.out` files with the pages' tables and the clock times with `recipes_jan02.log`. The commands run were the published ones, apart from the loops over finer meshes and vapour steps, which the pages name as not run.

**8. Two sentences reach further than the recipe** (small).
- `naca66mod312_laminar/README.md` line 45, "they repeat our values": the recipe has no run with N = 5. That is one of only two settled cases, and the judged rows of the table rest on those two. It was neither repeated nor can it be repeated with the published commands.
- `naca0012_natural_transition/README.md` line 43, "they repeat the table": the row with transition fixed at 0.51 chord is not in the recipe.

---

## Not checked
- No flow was computed again; I did not run the public recipe of either page.
- The measured pressures of Case 9 and table 6.2 of the report (an earlier review covered them); only page A6-6 was compared with its image.
- The low-drag points of the NACA figure below a lift of 0.44 were compared by eye only. My reading of the lift curve comes from a coarse scan and has not been checked by anyone.
- The bubble in finding 6 is read from the speed in the first cell at the wall, with my own formula, not with the solver's.
- Whether a shorter ramp would settle 5 degrees or change 4 degrees.
- The solver's source code, and whether the known weakness in the wall value of omega affects Case 9.
- The other sentences changed in the app's README by 34c683b beyond the cell count of 127,232, which is right.
