# Review F: other rows for the sharp-edge Fine mesh (branch outer-rows, 4203d8a) and the study behind them

Written 2027-01-01 16:48 (machine clock, Madrid zone). Own scripts and their printed output: folder `F/`. Processor only; nothing under review was changed.
Short names: **Fine** = the app's Fine mesh for a sharp trailing edge (m in the study). **b7w** = the proposed setting `1.12;0.05,1.07;10,1.2`. One count = 0.0001 of drag coefficient. `PLAN` = `validation/mesh_family_20270101/PLAN.md`.

## Verdict: ACCEPT WITH CHANGES
- **The option** may go in, switched off, after findings 1, 2, 9 and 10 are settled. With the option unused, all meshes are bit for bit what they were.
- **The default must not change yet.** The option's mesh of hydrofoil C97 fails the app's own mesh check, so the app would refuse to run it. The mesh that the study ran is a slightly different one and passes.
- **The finding is real:** Fine has too much pressure drag on the laminar section, and the cells off the section cause it. The size of the error is less certain than stated, and it is not a general figure.

## Findings, worst first

**1. The option does not build the mesh that was tested, and the app refuses it on the hydrofoil.** (`mesh_remap.jl` 721-729; `lowspeed_worker.jl` 150.) *Blocks the default.*
The app does not run a Fine mesh that fails a check. One check limits the growth from cell to cell away from the wall to 1.2 (G2e). I built the meshes of all six C97 positions (`study_meshes.jl`, `scan.jl`):

| largest growth, limit 1.2 | p1 | p2 | p3 | p4 | p5 | p6 |
|---|---:|---:|---:|---:|---:|---:|
| Fine today | 1.2045 | 1.2031 | 1.2025 | 1.2036 | 1.2025 | 1.2022 |
| option, b7w | 1.2447 | 1.2395 | 1.2365 | 1.2419 | 1.2366 | 1.2344 |
| study's b7w (`regrow.jl`, the check's own figure) | 1.1748 | 1.1728 | 1.1717 | 1.1737 | 1.1717 | 1.1711 |

- Place: about 0.10 chord off the nose, where the generator's mesh lines have a one-node kink. The option puts its denser rows on the old kinked lines. `regrow.jl` runs a spline through the finished nodes and smooths the kink.
- PLAN's "within 0.05 cell heights" is true (I find 0.047 at most) but hides this, because a small shift of one node changes the ratio of two neighbouring cells.
- It depends on where a row happens to fall: start height 0.06 instead of 0.05 gives 1.16 to 1.17, growth 1.06 gives 1.25 to 1.26.
- **Fine today is refused by the app on all six positions too** (and on NACA 0004, 1.237, and the 66(mod) section, 1.2022; there the option passes). The published C97 table was made with a script that does not look at the checks (no script of the study calls them either). The standard (row V12) asks for such exceptions to be listed.
- *Suggest:* place the rows as `regrow.jl` does. My trial of that inside the option's code gives 1.171 to 1.175 on all six. Add C97 to the test. State the failed check beside the C97 table.

**2. On this branch the app refuses every low-speed run.** (`apps/airfoil_web/manifests/lowspeed_snapshot_manifest_s1030.toml` lines 26 and 37.) *Blocks the merge, easy to cure.*
The commit changes `knobs.jl` and `mesh_remap.jl` but not the list of fingerprints the app compares them with. I ran the app's check (`guard.jl`): "has modified solver files (src/pbcav/knobs.jl, src/pbcav/mesh_remap.jl); refusing to run". `pbcav_snapshot_guard` makes the same check; I did not run that test itself. *Suggest:* update the list in the same commit, as b208a00 did.

**3. The limit value 63.43 counts is not safe, and PLAN does not say so.** (PLAN 37, 62, 74, 105.) *Misleading.*
- I reproduce 63.43, but it comes with order 2.21; the pressure drag has order 2.12. The standard (V4) calls anything outside 0.5 to 2.1 "not in the asymptotic range". PLAN shows this only through U = 4.24 and never gives the order.
- The same three values give 63.28 with order 2, 62.73 with order 1.5 and 61.60 with order 1. My separate fit of the runs with other rows (finding 7) leads to about 62.7 to 63.8.
- So Fine is about 2.0 to 3.1 counts too high (3 to 5 %), not "2.38". PLAN's "error 0.01" for b7s has no meaning.
- b7w passes its rule (1.19) only if the limit is above 62.76. b7 (margin 0.08) already fails with order 2.
- *Suggest:* give the order and a range, and judge candidates against the range. The run on 645,120 cells was still waiting when I wrote this. From the three meshes I expect 63.84 there (pressure 20.83, friction 43.01). Below about 63.5 the limit is too high.

**4. "3.8 to 5.4 % too much drag" is not a range of the mesh error, and it holds for one flow only.** (PLAN, first readings.) *Overstated.*
- 5.4 % is case N4, where the transition point moves from mesh to mesh (lower side 0.6467, 0.6484, 0.6416), and only the finest mesh took the separation from the wall friction. There the friction goes up and down, so no order exists for it. Only 3.8 % (stations held) is a mesh error.
- Everything rests on one section, one angle, one Reynolds number. Fine's total drag is 0.6 % too low on C97 conditions 3 and 5 and right to 0.03 % on condition 1 (sums of the parts).
- The project's own NACA 0012 runs (`Validation/low_speed/naca0012_nasa_codes_sst/results/loads.csv`, branch validation-cases) put Fine only 0.9 % above the 254,466-cell mesh at 10 degrees and 0.6 % at 15. PLAN does not mention them.

**5. The second-stage rules cannot carry a change of default.** (PLAN 91-95, `run_second.sh`.) *Needs changes before the results are read.*
- It runs `regrow.jl` from worktree mf1, not the option. Nothing in it would show finding 1. It has no rule on the mesh checks.
- **N4b:** the window 63.98 +- 1.0 leaves out the case's own limit value, 62.47. A perfect mesh would fail.
- **H1b:** the limit 81.31 comes with order 3.81. PLAN corrected exactly this fault for condition 3, but not here. The sum of the parts is 81.48. My forecast for b7w is 80.96: 0.35 from 81.31 (passes), 0.52 from 81.48 (fails the 0.5).
- **T00, T10, T15:** the windows are 4 to 8 % wide, the effect looked for is about 1 %. These rules can hardly fail.
- Missing cases are listed under (d).

**6. On the hydrofoil the new rows move the total drag away from the truth.** (PLAN, reading of 16:12, says so; the decision does not weigh it.) *Serious for the decision.*
Condition 3: Fine 72.80, b7w 72.49, limit 73.25 counts, so 0.6 % too low becomes 1.0 %. Until now two errors cancelled. b7w cures one (pressure drag) and leaves the other (friction 0.9 counts, 1.5 %, too low). Turbulent sections are common in the app. *Suggest:* cure both together, or say plainly that turbulent drag gets slightly worse.

**7. The explanation holds, but the zone is stated too wide, and one effect is not understood.** (`mesh_remap.jl` 771-772: "all of it made by the cells from about 0.1 to 10 chords".) *Partly unproven.*
- I fitted the pressure drag of six runs (m, n, g8, o8, b7, b7w) with an error for each zone of distance, using the real cell heights (`where_error.jl`). Of Fine's 3.05 counts: below 0.15 chord 0.34, **0.15 to 3 chords 2.55**, 3 to 10 chords 0.25, beyond -0.09. Largest misfit 0.013, but with only one value to spare. With three zones each run is foretold by the others to 0.15 to 0.52 counts.
- b7 is worse than b7w because its own cells from 3 chords on are higher than Fine's, not because Fine is poor there.
- The rows run through the wake as well. "Off the section" and "above and below the wake" have not been separated.
- b7s has fewer cells along the wall and wake. From runs t and k I foretell 21.10 counts of pressure drag; it gave 20.61. So "640 cells are more than enough" is not shown, and every limit here carries about half a count of doubt.
- **What would overturn it:** the 645,120-cell run far from 63.84; a run with finer rows only in the wake columns that gives the same gain; the gain vanishing with the outer boundary at 100 chords instead of 30; no gain on a second section at high lift.

**8. The pair "first cell halved, all else equal" is not all else equal.** (PLAN 83, `run_all.sh`.) *Misleading.*
The number of rows stayed the same, so the growth rose from 1.1201 to 1.1264 and all cells off the wall became 4.6 % higher (0.1073 to 0.1122 of the distance). By finding 7 that alone gives about 0.3 of the 0.40 counts of extra pressure drag on the laminar section. Both pair meshes also fail a mesh check (1.1516 against 1.15). The pair does not measure the wall cell. On C97 its lift rule is missed (-0.44 %, 0.2 allowed), which PLAN does report. *Suggest:* repeat it with the growth kept and more rows.

**9. With a stall layer the option silently builds another layer.** (`mesh_remap.jl` 796, 815.) *Wrong instead of refused.*
Asked: equal cells of 0.0025 chord up to 0.2. Built with b7w: 0.00222 at 0.05, 0.00183 at 0.1, 0.00173 at 0.15. The receipt still says `stall_h=0.0025`. The app does not use this pair of settings today. *Suggest:* refuse it.

**10. A wall growth other than the old one silently changes the first cell.** (Same function.) *Wrong instead of refused.*
Asked first cell 1.0e-6. Found: 6.7e-7 with wall growth 1.08, 5.0e-7 with 1.06, 1.68e-6 with 1.2. The receipt (`h1ref`) keeps 1.0e-6, and the app prints the asked value too. For b7w it is right (1.002e-6). *Suggest:* keep the first cell, or refuse a wall growth that differs from the mesh's.

**11. The growths named are not the growths built.** (`knobs.jl` 427, `mesh_remap.jl` 785-795.) *Text wrong.*
The option scales the old growth, and the old rows hardly grow beyond 7 chords. At 20 chords 1.18 is asked and 1.04 found; at 5 chords 1.089 and 1.123; at 0.1 chord 1.077 and 1.062. In plain words b7w has cells 0.61 to 0.67 times Fine's from 0.1 to 3 chords, equal ones at about 8 to 9, and 1.3 to 1.5 times higher ones beyond 15.

**12. The recorded mesh fingerprint does not see the rows.** (`lowspeed_worker.jl` 137, 180, 423; an old weakness that now matters.) *Medium.*
`mesh_x_sha256` in every result is the generator's, the same with and without the zones. After a change of default, old and new Fine results would carry the same fingerprint. A saved flow is checked by it and by its size: old against new Fine is caught by the size, but 1.07 and 1.0705 both have 162 rows and would be taken for the same mesh (nodes up to 0.038 chord apart). *Suggest:* record the fingerprint of the nodes that are solved.

**13. Small points.**
- The printed list of settings now names the new option in every default run. The project's rule for new options is silence at the default (`knobs.jl` 738-743); the name is missing there.
- No limit on the rows: `1.001;0.05,1.07;10,1.2` is accepted and asks for 7,132 rows.
- With `PB_MESH_REMAP=none` the zones are ignored without a word, as the other remap settings are.
- The test uses one section (NACA 0012). It cannot see findings 1, 9 and 10.
- The time rule (30 %) is below the noise: Fine on condition 3 took 143 s for 157 steps, and the pair mesh with as many cells 188 s for 164. Count cells times steps instead.

## Answers
**a. The option.** Right: the spline and its ends, the even number of rows, wall, wake cut and outer boundary, merged wake columns, refusal of a blunt edge, the default path. It passes the app's checks on NLF(1)-0416, NACA 0004, 0006, 0009, 0012, 0024, 0030, 4412, 4221, 6409, 9415, 65-415, a 66(mod) section, and controls turned by 10 to 30 degrees (162 rows; 145,152 cells, 160,704 with a hinge). It also works on Standard's rows (128 to 148). The mesh does not depend on the angle or the Reynolds number. Wrong: findings 1, 9, 10, 11.
**b. The claim.** Direction and cause: supported. Size: about 3 to 5 %, for this flow only. 63.43 is not safe (findings 3, 4, 7).
**c. The choice.** b7w is the right pick, but not by the rules as written down. PLAN asks that "the app's own mesh checks pass" and never reports the result. By that rule b7 is out (growth 1.232 against 1.2, on both sections) and b7s is out (outlet cells 1,066 times longer than high, limit 1,000), whatever the time. Instead b7 was dropped for a time taken on a busy machine and for a small margin that is no rule. Numbers in PLAN: all that I recomputed agree, except -0.45 %, which is -0.44 %.
**d. Enough for a default? No.** Missing:
- the option itself instead of `regrow.jl`, with the mesh checks as a rule;
- a second laminar section, and a second lift on the first one;
- a low Reynolds number (1e6 or less, with a laminar bubble);
- a sweep up to the largest lift, not one point at 16 degrees judged by one finer mesh;
- a deflected control with a sharp edge, run and not only meshed;
- the stall correction, and the time march, which the app also offers;
- lift on the hydrofoil: from Fine to the finest mesh the changes grow (0.00012, then 0.00015), so it has no limit value yet;
- time on a quiet machine. Spalart-Allmaras is not offered in the app; one run is enough, for the command line.
**e. What the app should say now.**
- Fine, sharp edge: "On a laminar section at a lift coefficient of 0.94 the drag was about 3 to 5 % too high. On turbulent sections it was within about 1 % of finer meshes."
- Standard: "The total drag can look right because errors cancel." On the laminar section it is within about 1.5 % of the range in finding 3; on C97 it is 4.9 % (condition 3) and 4.3 % (condition 1) too low; on NACA 0012 3.5 to 5.9 % below NASA's programs.
- "All checks passed" says nothing about accuracy.
- README lines 590-592 say that Fine on a sharp edge equals Standard and is not offered. Line 476 says the opposite. If the default changes, the count 127,232 must change in the README, `lowspeed_backend.jl` 103-105, `server.jl` 186, `workflow_help.js` 23 and `workflow.js` 142 ("1.7 times"), and results must name the mesh version.

## Checked and found right
| Claim | Author | Mine |
|---|---|---|
| Limit and U, N4g and N4 | 63.43, 4.24; 62.47, 4.18 | same |
| Pressure drag limit, N4g | 20.35 | 20.35 (order 2.12) |
| C97 condition 3, limits of the parts | 10.83, 62.42 | 10.83, 62.42; with the fourth mesh 10.85, 62.47 |
| Forecast of the fourth mesh for condition 3 | came true | confirmed |
| Split by direction | n 108 %, sum -1.56 | same |
| Errors of n, o8, b7, b7w, g8 | 0.82, 0.97, 1.11, 0.52, 67.28 counts | same |
| Meshes without the option | bit for bit | confirmed on Fine, Standard, stall layer and a blunt-edged mesh |
| Option against `regrow.jl` | within 0.05 cell heights | 0.047 at most (but finding 1) |

- The limits made 50 times tighter on condition 3 (H3tight2) give the same figures in every printed digit: the runs are settled.
- The option's own test passes here (18 checks).
- g8, which went against the author's first explanation, was reported openly, and the explanation was changed before the next runs.

## Not checked
- No flow was computed. N4gx, N4gtight2, H2 and all of the second stage had no result when I wrote this.
- Graphics-card memory and speed with 162 rows; the adjoint (exact sensitivities) on the new rows; other solvers.
- The outer boundary at 30 chords, which all limit values here share.
- C97 from the drawing's point files (they are in millimetres; I used the study's unit-chord files).
