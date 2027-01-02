# Review J: Validation folder, area hydrofoil_and_cavitation (20 cases), three unreviewed readings, and the drag question

Work began 2027-01-01 23:08, finished 2027-01-01 23:30 (machine clock). Reviewer J, who built none of it.
Branch `validation-cases`, commit 74de68d with the lead's uncommitted edits of that hour; line numbers as the files stood between 23:10 and 23:30.
Paths are relative to `Validation/hydrofoil_and_cavitation/` unless they begin with `Validation/` or `PRIV/` (the private tree). My scripts and their printed output are in `J/` beside this file. Nothing was changed outside `J/` and this report. No flow solver was run; the panel method was (52 points, `J/polar.txt`).

## 1. Verdicts

| What | Verdict |
|---|---|
| **The area, 20 cases** | **ACCEPT WITH CHANGES.** Every number I recomputed or traced is right. What has to change are statements made from them, above all those about drag in water tunnels (J1, J2) and some one-sentence summaries. |
| 1a. Wall pressures against the taps | **ACCEPT WITH CHANGES.** All figures reproduced. One measured run is left out without a word (J9), and one "agrees" hangs on 0.0008 (J8). |
| 1b. C97 in the second solver, conditions 1, 2, 4, 6, and condition 2 of the mesh family | **ACCEPT.** Every margin, drag difference, order and limit reproduced with a method of my own. Two small remarks (J17). |
| 1c. Thin plate against Acosta's theory | **ACCEPT WITH CHANGES.** Theory and comparison reproduced. The page does not say that the judged runs use another vapour setting than the other cavity cases (J7). |
| 4. DRAG_QUESTION.md | **Not supported as it stands.** That the gap exists without vapour is shown. That "the larger part is probably the tunnel's" is not: for a rough nose, the surface the page judges, a wind tunnel gives the same drag as the water tunnel (J1). |

Good, and to be kept: misses stand in the tables, void runs are named, settings chosen on a case are named, and no reference value I compared with its source was wrong.

## 2. Findings, the most misleading first

### Serious

**J1. The missing drag is put down to the water tunnel, but a wind tunnel with the same kind of surface gives the same drag.**
- Where: `naca66mod_9pc_wetted/README.md:47` "a larger part probably the tunnel's", `:49`, `:50`; `naca66mod_9pc_sheet/README.md:41`; `naca66mod312_wetted/README.md:52` "A wind tunnel, on a near twin ..., does not show the extra drag"; `Validation/README.md:10` "so much of this probably belongs to the tunnels"; `PRIV/validation/hydrofoil_cases_20270101/DRAG_QUESTION.md`, "Reading".
- What is wrong: the judged row compares our flow with the tunnel's **rough** nose (0.0147). The argument against the tunnel then uses the wind tunnel's **smooth** nose (0.0080 against 0.0132). The rough curve of the same Langley page is on file (`Validation/panel_method/naca66209_langley_panel/reference/drag.csv`) but was quoted only at Re 6 million, without bringing it to the water tunnel's Re 2 million.
- What is true (`J/drag_table.txt`): Langley rough, same lift, brought to the water tunnel's Reynolds number with friction falling as Re^(-1/6):

| Water tunnel, rough nose | Lift | Drag measured | Langley rough, brought over | Difference |
|---|---|---|---|---|
| 1987, 1 degree, run 156 | 0.303 | 0.0108 | 0.0104 | +4 % |
| 1987, 2 degrees, runs 155 and 149 | 0.419, 0.411 | 0.0132, 0.0114 | 0.0123, 0.0122 | +7, -7 % |
| 1987, 3 degrees, runs 144 and 143 | 0.531, 0.524 | 0.0135, 0.0095 | 0.0134, 0.0119 | +1, -20 % |
| **1987, 4 degrees, run 128 (the judged one)** | 0.633 | **0.0147** | **0.0148** | **-1 %** |
| 1987, 6 degrees, run 120 | 0.786 | 0.0217 | 0.0184 (just past the curve's end) | +18 % |
| 1982, -2 to 3 degrees, nine runs | 0.00 to 0.50 | 0.0112 to 0.0143 | 0.0104 to 0.0120 | +5 to +19 % |

- The exponent matters little: at 4 degrees 0.0139 (power 1/9) to 0.0153 (power 1/5). The rough wind tunnel also shows the growth with lift: 0.0090 at lift 0.23, 0.0147 at 0.75.
- Limits of this comparison: the grains differ (Langley 0.00046 chord over 8 % of the surface; Caltech 1982 0.00067 chord over 1.5 %; the 1987 grains are not described in our transcription), and so do camber and mean line.
- So for the rough nose up to 4 degrees the roughness our solvers leave out is **enough** to explain the gap. Side walls are not needed there. A tunnel share is indicated for the **smooth** nose (measured 42 to 58 % above the smooth wind tunnel from 2.5 to 4 degrees, mean of each test) and at 6 degrees.
- Correction: turn the order round on all four pages: "With a rough nose the gap up to 4 degrees is as large as the drag of roughness measured in a wind tunnel, which our solvers leave out. With a smooth nose the water tunnel lies above the wind tunnel; why is not known."

**J2. "Drag in water tunnels is 24 to 47 % too low, with and without vapour" rests on selected runs; others of the same sheets are left out without a word.**
- Where: `Validation/README.md:10`; `naca66mod_9pc_wetted/reference/loads_other_angles.csv`, headed "the same model at other angles"; DRAG_QUESTION.md.
- Left out of that table: rough 1 degree (run 156, 0.0108); rough 2 degrees, run 149 (0.0114; quoted is only run 155 with 0.0132); rough 3 degrees, runs 143 (0.0095) and 144 (0.0135); all smooth runs at 0 to 3 degrees. At 3 degrees and Re 3.1 million a smooth turbulent wall gives 0.0096, the tunnel 0.0095. Against run 149 our 0.00969 is 15 % low, not 27 %.
- The sister page contradicts the sentence: `naca66mod_9pc_older_solver/README.md:31, :34` has drag **with vapour** 13.5 % low, and its figure (line 50) shows both 3-degree runs.
- In fairness: run 143 is probably the odd one. The 1982 test gives 0.0143 there, and the 1987 report warns that the mounting plate could touch the wall at high loads, which made the drag read too low (it says that such runs were left off the sheets). That is a reason to name the run, not to drop it.
- Correction: put every run without vapour into the table, mark those with first vapour, and write "0 to 47 % too low with a rough nose, mostly 15 to 30 %". With a smooth nose at 0 to 2 degrees it is the other way round: our turbulent value is up to a third **above** the tunnel's, because the real flow is partly laminar.

**J3. The earlier test of the same model in the same tunnel is not mentioned.**
- Where: `naca66mod_9pc_wetted/README.md:9, :48, :52` and `reference/SOURCES.md`. Report HSWT 1139 of 1982 is transcribed on this computer (`PRIV/memory/project_docs/2026-09-14_TIER1C_CALTECH_TABLES.md`, section 2).
- What it changes:
  - Smooth nose at 4 degrees: 0.0148 to 0.0159 in 1982, 0.0132 in 1987. So the sentence "The smooth model had 0.0132, a third of the way from the rough one's drag to ours" (`:48`) has no footing: the smooth model of 1982 had **more** drag than the rough one of 1987.
  - Roughness **lowers** the lift by 0.02 to 0.04 in 1982 and **raises** it in 1987 (4 degrees: 0.633 rough, 0.597 smooth). At 3 degrees, rough, the two tests differ by 6 to 7 % in lift (0.496 against 0.524 and 0.531). Our lift error of 5.5 % is no larger than that.
  - Stated accuracy of the drag: 0.5 lb in 1982, which is 0.0008 at 50 ft/s; 0.10 lb in 1987, which is 0.0003 at 39 ft/s. The difference between the tests (0.002 to 0.003 at 4 degrees, smooth) is far larger than either.
- Correction: add the 1982 rows; say that the same model repeats only to about 7 % in lift and 6 to 20 % in drag.

### Medium

**J4. `naca0015_inception`: "agrees" by limits that were 26 to 28 % wide on the side where we fell, two of three written after the first result was known.** `README.md:23-25, :31, :39`; `Validation/README.md:96`. The page is open about it, but the index shows a plain "agrees", `case.toml:10` says "before the run", and the builder's own note (`BUILT_hydrofoil_and_cavitation.md:8`) says a strict reader would say PARTLY. I say PARTLY: one angle in between, two angles 10 and 12 % too high. Also: the index says "10 to 12 %", the page's first sentence "10 to 17 %" (both true, against different speeds).
  - `README.md:36` "In a tunnel, vapour starts later, because the water needs small gas bubbles and a little time" is a guess written as a cause. The report blames the walls (its page 7) and calls the agreement with theory good up to 6 degrees. At 4 degrees and 6 m/s vapour started **earlier** than theory (1.52 against 1.39), which the sentence excludes.

**J5. `naca66mod312_sheet`: the one "agrees" in length depends on the stretch of time chosen, and the page leaves out the tunnel's angle.**
- `README.md:24, :41`: mean over the last cycle 0.391 to 0.393 (allowed up to 0.400). Over the last 11.7 chord times, the stretch used for lift and drag, it is 0.403: a miss. Length and loads should use the same stretch; then it does not agree, as the first sentence already suggests.
- `README.md:16`: the paper (page 96) says a check by the lift gave an **effective angle of 6.5 degrees** for the pressure tests, from which the length 0.30 at 1.41 comes. SOURCES.md says so, the page does not. Ours was run at 6. At 6.5 our sheet would be longer still.
- `README.md:3, :9` "steady sheet", "stood still": the paper calls these sheets "unsteady but ... stated to be stable", closure pulsing at 23 Hz for 0.3 chord.

**J6. `naca66mod_9pc_older_solver/README.md:30, :31`: two of its five "agrees" come from a run the page itself marks "not settled".** Set them to "for information", as the folder does elsewhere. The third row of that run (length, a miss) should go with them. The count is then 3 of 7.

**J7. `flat_plate_partial_cavity_theory`: what was run is not what was registered, and only half of that is said.**
- The judged states use vapour rates ten times the solver's usual ones (`setup/run.sh:10`, cprod=3000). `README.md:42` mentions both but not which one the table shows. All other cavity pages use the usual rate. At the usual rate no state settled unless a lower bound on the density was relaxed; `ACOSTA.md:942` itself concludes that the model as registered is untested. Say so.
- Ten cavitation numbers were registered (`ACOSTA.md:491`); 0.548 and 0.525 were never started. The page says eight.
- At 1.33 the theory's sheet is 0.099 chord long and the limit is 0.10: that point cannot fail. And the folder's list gives 0.10 for **measurements** only (`Validation/README.md:209`), not for theory. Judge the share of the length (28 %) or say that the limit does not discriminate.

**J8. `clarky_wetted_pressure/README.md:23`: "agrees" at 4 degrees with 0.0492 against 0.0500.** Every variant on file misses: high cavitation number 0.0530, unsmoothed outline 0.0530, less compressible water 0.0507. The 6-degree row uses the high cavitation number, the 4-degree row does not; with the same choice for both, neither agrees. Say "at the limit".

**J9. `naca66mod_9pc_wetted`: run 135 is missing from the page.** It is the only rough run at 4 degrees that the tunnel calls fully wetted (run 128 is at first vapour). It stands in `reference/pressure.csv` and SOURCES.md, but the page never names it. Against it the mean distance is 0.0479 (run 128: 0.0402), worst tap -0.114. In less compressible water 0.0314 (0.0257). The sentence "within 0.01 of the taps between 0.11 and 0.56" (`:54`) holds for run 128 only; against run 135 it is 0.011 to 0.022. The one lower tap (0.046 to 0.07 too high) is left out of the mean without a word.

**J10. `naca66mod_9pc_wetted/README.md:52` offers the thick trailing edge as a reason for our high lift. The project's own results say the opposite.** With the true 0.6 % edge the older solver gives **more** lift (0.585 against 0.558, `naca66mod_9pc_older_solver/README.md:28, :40`), and so does the panel method (0.686 against 0.599 at 4 degrees, `J/polar.txt`). Drag at the same lift changes by about 1 % in the panel method. Remove it here and as a candidate in DRAG_QUESTION.md.

**J11. `Validation/README.md:12` "Only short sheets are right."** The thin plate's sheets of 0.05 to 0.34 chord are 15 to 46 % too short, and on the Clark-Y at 8 degrees the sheet is too long. Write "one short sheet, on the 9 % section, is right".

**J12. `hydrofoil_three_solvers/README.md:3` "at the required lift ... the same drag within 2 %".** The table compares drag at the same **angle** (`:25`), where our lift is 4 % higher; the worst condition is +2.2 %. Say "at the same angle, 1.6 % on average".

**J13. `naca66mod312_wetted/README.md:3` "it agrees with the tunnel only at 3 and 4 degrees"** is true of the lift only; the drag there is 25 and 35 % low (`:36, :38`) and was still falling (`:50`). Line 52, "about one chord, or less, from side wall to side wall": this model has 1.28 chords.

**J14. `clarky_breathing_cavity/README.md:3` and `Validation/README.md:84`, "about as often as in the tunnel",** rests on our own conversion of the paper's frequency, made after the runs. Against the paper's numbers as printed, ours are 29, 31 and 58 % higher at 8, 10 and 12 degrees; the table shows only the last. At 12 degrees the speed we work out (6.87 m/s) lies below the paper's range (7 to 10.2). Show all three or put the condition into the sentence.

### Small
- **J15.** `naca66mod312_laminar/README.md:3`: "7 to 8 %" is 6.5 and 8.0 %.
- **J16.** `naca66mod_9pc_sheet/README.md:43`: "The pressure rise behind the sheet, where the worst tap lies". The worst tap is at 0.90 chord, with the same excess as without vapour. Behind the sheet the distances are +0.006 (0.26) and -0.060 (0.33).
- **J17.** `hydrofoil_c97_two_solvers/README.md:3`: "2 to 3 %" is 2.0 to 3.4 %. Line 29: an angle 0.23 degrees smaller means about 5 % more lift at the same angle at condition 1; the page does not say it. The reading is now reviewed: `case.toml:13` and line 57 can change.
- **J18.** `naca66mod_9pc_wetted/case.toml:13` said `reviewed = true` while line 58 said the pressure comparison was not. With this review both can say yes, after J9.
- **J19.** `naca0012_re1000_wake/README.md:28`: reference swing 0.045, but the sources span 0.02 to 0.05; show the span.

## 3. Claims recomputed

| Claim | Author | Mine | Verdict |
|---|---|---|---|
| 9 % section, no vapour, rough nose, mean distance of 12 taps | 0.0402, worst -0.0991 | 0.0402, -0.0991 | reproduced |
| the same, smooth nose | 0.0557 | 0.0557 | reproduced |
| the same, less compressible water | 0.0257 | 0.0257 | reproduced |
| 9 % section with sheet | 0.0342, worst +0.0829 | 0.0342, +0.0829 | reproduced |
| Clark-Y 4 and 6 degrees | 0.0492, 0.0640 | 0.0492, 0.0640 | reproduced |
| the same, less compressible | 0.0507, 0.0526 | 0.0507, 0.0526 | reproduced |
| the same, angle from the flat bottom | 0.183, 0.186 | 0.183, 0.186 | reproduced |
| Clark-Y with vapour, 8 and 10 degrees | 0.0908, 0.201 | 0.0908, 0.201 | reproduced |
| C97, room at the lift, conditions 1, 2, 4, 6 | 0.0063, 0.0050, 0.0088, 0.0330 | the same | reproduced |
| the same, 0.25 degrees more | 0.0017, 0.0017, 0.0054, 0.0240 | the same | reproduced |
| C97, conditions 3 and 5 (reviewed before) | 0.0063 / 0.0032, 0.0065 / 0.0034 | the same | reproduced |
| C97, drag against the first solver | +2.0 to +3.4 % | 2.03, 2.56, 3.02, 2.25, 3.01, 3.41 % | reproduced |
| C97, 0.0017 in speed and depth | 0.06 knots, 3.3 cm; 0.10 knots, 4.5 cm | the same | reproduced |
| Mesh family, condition 2: drag on three meshes | 74.68, 74.52, 74.58 counts | the same | reproduced |
| the same: order of friction, of pressure drag; limit of the lowest pressure | 1.42, 2.44; -0.3668 | 1.42, 2.44; -0.36682 | reproduced |
| the same: room at lift 0.26 | 0.0128 | 0.01285 (less the mesh error 0.01247) | reproduced |
| Acosta's length and lift formulas | equations 9 and 12 | both read on the page image; my own numerical solution comes within 1.5 % and 0.7 % | reproduced |
| Thin plate, length, mean distance | 0.0561 chord, 27.8 % | 0.0560, 27.7 % | reproduced |
| Thin plate, lift, mean and longest sheet | 8.09 %; 1.03 against 1.15 | 8.09 %; 1.026 against 1.148 | reproduced |
| 312 sheet, mean length over one cycle | 0.393 | 0.391 over 9.9 chord times | reproduced; 0.403 over the stretch used for the loads |
| Clark-Y frequency against the numbers as printed | +58 % (12 degrees only) | +29, +31, +58 % | reproduced, two not shown |
| "larger part probably the tunnel's" (rough, 4 degrees) | 0.0147 against 0.0105 | rough wind tunnel brought over: 0.0148 | **not supported** |
| "24 to 47 % too low, with and without vapour" | | about 0 to 47 % over all runs; 13.5 % in one of ours with vapour | **not supported** |
| "a third of the way" (smooth nose) | 0.0132 | 0.0148 to 0.0159 in the 1982 test | **not supported** |

## 4. Which case got which check
P = page read against table, sources, case.toml; R = sample of reference values compared with the source; T = our numbers found in raw logs; N = recomputed.

| Case | P | R | T | N |
|---|---|---|---|---|
| clarky_breathing_cavity | x | x (table 5, equation 9) | | x (frequency) |
| clarky_cavity_length | x | x (table 4, all rows) | x 39 of 39 | |
| clarky_cavity_pressure | x | x (tables 1, 3, all rows) | x | x |
| clarky_wetted_pressure | x | x (tables 1, 3, all rows) | x | x |
| flat_plate_partial_cavity_theory | x | x (equations 9, 12) | x 6 of 6 | x |
| hydrofoil_c97_two_solvers | x | x (table 1: lifts, limits) | | x |
| hydrofoil_mesh_convergence | x | no measured reference | x | |
| hydrofoil_three_solvers | x | x (table 1: Re, lifts) | | |
| naca0012_nasa_codes | x | x (SST forces, against our transcription only) | x | |
| naca0012_natural_transition | x | other program | x 5 of 5 | |
| naca0012_older_solver | x | as nasa_codes | raw deleted | |
| naca0012_re1000_wake | x | | raw deleted | |
| naca0015_inception | x | x (table 1, all rows) | x 3 of 3 | |
| naca66mod312_laminar | x | other program | x 5 of 5 | x (percentages) |
| naca66mod312_older_solver | x | x (table I: 18.00 Hz, 0.304) | raw deleted | |
| naca66mod312_sheet | x | x (table 2, figures 6 and 7) | x | x (length) |
| naca66mod312_wetted | x | x (table 2; figure 5 by eye) | x | |
| naca66mod_9pc_older_solver | x | x (transcription only) | raw deleted | |
| naca66mod_9pc_sheet | x | x (transcription only) | x | x |
| naca66mod_9pc_wetted | x | x (transcription only) | x | x |

All values compared were right. Where "raw deleted" stands, the numbers rest on dated notes; the pages say so.

## 5. The drag question

**Supported.** The gap is there without vapour. Compressibility of the stand-in water is not the cause (drag changes by 1 to 4 %). Two solvers and the panel method agree on a smooth turbulent wall. Our solvers leave out the drag of roughness.

**Not supported.**
- "Grows with lift; the wind tunnels do not" (19:33 and 21:19 entries). The rough wind tunnel does (J1). The note's own rough comparison grows from 13 to 36 %.
- "Smooth nose: the water tunnel is the outlier" is right from 3 degrees up, but not "65 %" as a general figure. At 0 to 2 degrees the smooth water-tunnel drag (0.0065 to 0.0093) lies **between** natural transition (0.0035 to 0.005 at 0 and 1 degree) and a fully turbulent wall (0.0091 to 0.0096). That looks like early transition in a less quiet stream, not like extra drag.
- The bracketed panel value at 6 degrees (0.0137, lift 0.721) is not firm. The published version (73f5227) gives 0.0120 at lift 0.759 with the same settings; at 2 and 4 degrees both give the same. I did not look for the cause.

**What the tunnel's tables say about the smooth nose.** The excess over the smooth wind tunnel in 1982 is 0.0015 at 2 degrees, 0.0038 at 3 and 0.0071 at 4. Leakage through the end gaps should grow with the square of the lift (a factor of 2 from 2 to 4 degrees), a tilted balance axis with the lift itself (1.4). Found is a factor of 5. Something sets in between 2 and 4 degrees, where transition jumps to the nose: a small separation bubble there, or a disturbed nose, fits better. At 4 and 6 degrees smooth and rough have nearly the same drag. This is my reading, not proven.

**Explanations not considered in the note.**
1. Roughness at the right Reynolds number, as above.
2. End gaps, from the tunnel's own data: run 210 was made "to obtain gap size effect on cl and cd", and the gap opens by 1.13 thousandths of an inch per psi. At 0 degrees the lift falls from 0.213 to 0.191 and the drag rises from 0.0067 to 0.0089 as the pressure goes from 6.8 to 17.7 psi. First vapour changes in the same runs, so it is a hint only, but the lift falls with pressure in every smooth pair. Nobody has read the report's figure 2 for it.
3. Corrections of the balance: the mounting-plate corrections to the drag (0.0003 to 0.004 in 1987) are as large as the gap.
4. Dependence on speed: at 3 degrees, rough, 0.0135 at 29 ft/s and 0.0095 at 59 ft/s.
5. Nose separation on the smooth model.
6. Choice of runs (J2).

**The single test that would decide most.** Give one solver the drag of a rough wall (grain height as input, over the roughened stretch only). First compute the Langley rough section (eight points). Then, **without changing anything**, compute the Caltech rough nose from 0 to 6 degrees, with its own grains. If that brings 0.0105 to about 0.0147 at 4 degrees, the tunnel is cleared for the rough nose, and only 6 degrees and the smooth nose remain. If not, the remainder is the tunnel's share, as a number. The run now going on the Langley section cannot decide this: it tests our drag without roughness, and there the panel method, which agrees with the solver on a turbulent wall (0.0106 and 0.0105), is already within 3 % of the smooth wind tunnel above a lift of 0.44. Until then, the table in J1 costs nothing and should be on the page.

## 6. What I did not check
- The two Caltech reports themselves: they are not on this computer, only our transcription. All my statements about them rest on it.
- The Langley points were taken from the project's table, not read again from the curve.
- NASA's forces against NASA's page; the SA rows; the sources of `naca0012_re1000_wake`.
- Figure 3a of the 2003 Poitiers paper (loads of the 312 section at 3, 4, 5 and 8 degrees).
- The raw files of `hydrofoil_three_solvers` (interpolated values) and of the older solver (deleted).
- The pictures on the pages, and whether the commands repeat the runs (being tested by others).
- For about ten seconds at 23:27 two Julia processes of mine ran at once (a table script beside the panel method), against the rule of one.
