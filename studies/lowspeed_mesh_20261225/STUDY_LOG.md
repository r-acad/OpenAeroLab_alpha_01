# Low-speed mesh for blunt trailing edges: a real curve instead of a polygon (WP7)

Started 25 December 2026, evening. Row 7 of the mesh standard (`../mesh_review_20261212/STANDARD_V2.md`, section 4); user, 25 Dec: "What's next?" (item 2 of the order in the handover). Code: worktree `TEMP_DELETEABLE/ui1`, branch `low-speed-mesh`, from `main` 0d70e76.

## 1. Which results are affected

Airfoil Lab's low-speed solver has two meshes. A section with a SHARP trailing edge gets 384 (Standard) or 640 (Fine) surface points straight from the curve, with the nose clustered: not affected. The hydrofoil section is one of these. A section with a BLUNT edge (every NACA four-digit section as the app draws it, and every Gurney flap) gets a mesh of 192 surface cells that is halved once (Standard) or twice (Fine), with each new point in the middle of a straight segment: affected.

## 2. What was wrong (`meshes.jl`, incidence 2° or 8°)

- The nose turns by the same angle at every second point on both levels: 15.5° on NACA 2412, 17° on 6412, 27° on 6409, 50° on 0006. The standard asks for less than 4.8° on Standard and less than 2.4° on the level that is delivered (S2), and for every wall point on the curve (G1).
- The jumps in cell size of the starting mesh stay as they are on every level.
- NACA 6412 and 6409 fail the automatic check of the largest angle (67.0° and 69.4° against 65°), about 0.15 chord below the nose.

## 3. What changes

1. `solvers/pbcav_s1030/src/pbcav/mesh_refine_curve.jl`, knob `PB_MESH_REFINE=curve` (default `midpoint`, the old mesh bit for bit): the new points come from the four-point rule along the mesh lines, and each new wall point is put on the section's own curve.
2. Airfoil Lab sets the starting mesh's nose interval from the section: 0.08 of the smallest nose radius, at most 0.002 chord (`PB_MESH_LE_DS`; it was the generator's own, about 0.004 chord). Same number of cells.

3. The strip's own check (P5) allowed an error of 1e-12 of the base height, 1.7e-15 chord on NACA 2408: less than the rounding of the coordinates. With a flap it refused that section. It now allows the rounding too.

Geometry (`sweep.jl`, `sweep_a.txt`, `sweep_b.txt`, `sweep_c.txt`; both sets of checks that the app's worker applies). Standard, 39 NACA four-digit sections from 6 to 30 % thickness: with the old mesh 21 pass, 13 are refused by the checks (2418, 2421, 2424, 4406, 4408, 4409, 4418, 4421, 4612, 6406, 6409, 6412, 6415) and 5 are not built (4424, 6418, 6421, 8412, 9412). With the new mesh all 39 pass; the nose turns by 2.2 to 4.6° at a point (old: 5.1 to 50°). `sweep_a/b` still show "no mesh" for the five with the new settings: the script built the old mesh first and stopped there; `sweep_c` is the corrected script. Fine (`gates_fine_a.txt`, `gates_fine_b.txt`; 0006, 2412, 2412 with a 1 % flap, 4412, 6409, 6412): all pass, 1.7 to 2.1°.

Without the option the mesh is bit for bit the public version's (6 meshes, 0012, 2412 and 4415, both levels, by hash). Permanent test: `tools/tests/pbcav_mesh_refine.jl`.

## 4. The flow test, written before any flow run

NACA 2412 at 2° and 8°, NACA 0006 at 4°, NACA 4412 at 10°; Re 3 million, turbulent from the nose, the app's own settings (steady mode, GPU). Each on four meshes: old and new, Standard and Fine. NACA 6412 at 2° on the new Standard mesh.

Adopted as the app's default if

- (a) every new run becomes steady by the app's strict criterion;
- (b) the drag difference between Standard and Fine is smaller with the new mesh in at least three of the four cases, and in none more than 1.2 times the old one (differences below 0.1 % count as equal);
- (c) the new Fine drag is within 1 % of the old Fine drag (0006 excepted: the old nose has a 50° corner);
- (d) computing time on Standard at most 1.3 times the old one.

Expected: (b) holds, and the lowest pressure on Standard comes closer to Fine. I do not expect the drag on Fine to move by more than 0.5 % on the 12 % sections.

If (b) fails, the smooth refinement and the nose interval are judged separately on NACA 2412 before anything is adopted.

**Change to this test, 26 December 00:06, while it ran:** the time limit of one run is 1,800 s instead of 900 s, and each mesh is its own process (`run_flow2.sh`), so that other jobs get the graphics card in between. The old Fine mesh of NACA 2412 at 2° had stopped at 900 s without being steady. The criteria are unchanged.

## 5. The independent review and what changed after it (26 December)

A reviewer who had not seen the reasoning tested the change on 162 coordinate files, flaps, both levels and other domains (`TEMP_DELETEABLE/ui1_tools/review_mesh`). Found and cured:

1. **Valid files refused.** The search for a wall point on the section's curve started from the nearest point of the file; near a thin trailing edge that can be on the other surface (NACA 65(2)-415 with a 0.002 base). It now starts from the point before plus the distance to this one.
2. **The flap-tip refinement of Airfoil Lab** (`gurney_refine`) could be accepted by the solver and then fail the run's own checks. Measured on NACA 0012, 2412, 4412, 6412, Standard, flap heights 0.5 to 5 %, one side and both: 60 cases so far, 45 accepted and all 45 outside the limits (cells across the base jump by 1.44, limit 1.2), 15 refused. It never gave a usable mesh, so the option left the app, in the way the server already has for retired options: old studies open with a note. The solver keeps `PB_BAFFLE_REFINE`.
3. **The nose interval** was measured on the app's interpolation, not the solver's. The solver now measures it on its own curve (`PB_MESH_LE_DS=nose:0.08`). On 2412, 0006, 4412 and 6412 it changes by less than 1 part in 100,000, so the flow runs made before this fix stand for the final mesh.
4. The refinement is refused outside free air: it would round the corners of a tunnel.
5. Smaller: the run's receipt leaves the option out at its default; the message file has its own include; an older solver without the function gets straight levels.

With the fixes, 139 of the 162 files pass both sets of checks (59 with the old mesh); none that passed before fails now (`TEMP_DELETEABLE/ui1_tools/review2/files_all.txt`). The 23 others also failed with the old mesh: bases too thick for the app, closed trailing edges, very thick wind-turbine sections, a few with kinks. A coordinate file with few points at the nose can turn by more than 4.8° (65(2)-415: 7.8°, before 19.5°).

**Second review, read 26 December 00:41** (an independent reviewer on the final version; scripts and output in `TEMP_DELETEABLE/ui1_tools/review3/`). No blocking defect; the findings of the first review are cured. Four errors in text, corrected at once: the README still offered the flap-tip refinement; a note of every flap result mentioned it; the comment in the app promised less than 4.8° of turning at the nose for every four-digit section (NACA 0003 has 6.3° on Standard and 3.2° on Fine, 6304 5.9° and 3.0°, 4205 4.83° and 2.43°); a comment suggested that an older solver can run Standard and Fine.
Its wider comparison: over 55 NACA sections, 51 flap cases, 30 files with four decimals and 13 files on Fine, no case passes with the old mesh and fails with the new one. The solver's default (`midpoint`) gives the same meshes bit for bit in three free-air cases; the tunnel was checked by reading only.
Open, and older than this work: a one-sided flap of 5 % chord, the largest the page offers, is accepted and then fails the run's checks (10 of 10 cases, old and new mesh).

## 6. Rule (b) failed at the first case; the two changes are judged separately (written 26 December 01:08, before any of the runs below)

NACA 2412 at 2°, all four runs steady:

| Mesh | Standard: drag (pressure + friction) | Fine: drag (pressure + friction) | Difference | Lowest pressure, Standard / Fine |
|---|---|---|---:|---|
| old | 0.009217 (0.002004 + 0.007214) | 0.009367 (0.002011 + 0.007356) | 0.000150 | −0.7801 / −0.7926 |
| new | 0.009137 (0.001883 + 0.007254) | 0.009322 (0.001923 + 0.007399) | 0.000185 | −0.7803 / −0.7792 |

The difference between the levels is 1.23 times the old one; (b) allows 1.2. So (b) fails, whatever the other cases show, and nothing is adopted on the rule of section 4.

**What I suppose.** The old mesh halves straight segments: Standard and Fine have the same many-sided nose, with the same 15.5° corners. Its error is in both, so it does not show in their difference. If that is right, the old mesh converges to the wrong shape. The friction changes by the same amount on both (0.00014).

**How it is tested.** A reference that uses neither change: the generator itself makes a mesh with 4 times the starting mesh's cells in each direction (`direct.jl`; as many cells as Fine; every wall point on the curve, nothing halved; the first cell and the nose interval are Fine's). It passes the app's checks (`direct_4.txt`; the first growth limit had to be 1.03 instead of 1.024). `direct` with 2 times the cells shows the reference's own change with the mesh; it misses one check (largest angle 69.9° against 65°).

Runs, 2412: at 2° `smooth` (only the refinement) and `nose` (only the nose interval) on both levels, `direct` on both; at 8° `direct` on Fine. Old and new at 8° are in the queue already.

**Rule.** I know the four runs above, nothing of the others. "Error" is the distance to `direct` with Fine's cells.
- (A) On Fine, at both angles: the new mesh's drag error is not larger than the old mesh's and at most 0.5 %, and its error in the lowest pressure is not larger than the old one's.
- (B) At 2° on Fine: a change that makes the drag error larger by more than 0.1 % of the drag, alone or added to the other, is left out.
- (C) On Standard at 2°: the new mesh's drag error is at most 2.5 % (the solver's own mean error against measurement is 2.8 %, `../laminar_transition`), and its error in the lowest pressure is not larger than the old one's. If the old mesh's drag error on Standard is the smaller one, that is stated in the reading and to the user.
- (a), (c) and (d) of section 4 stay as they are.

All met: adopted. (A) or (C) failed: not adopted, and the cause is found first.

**Interim, read 26 December, 01:32** (reference on Fine at 2°: drag 0.009314 = 0.001921 + 0.007393, lowest pressure −0.7793; `flow_c31.out`, `against_ref_a2.txt`):
- (A) at 2°: met. Drag error on Fine: new +0.09 %, old +0.57 %. Lowest pressure: new +0.0001, old −0.0133.
- What I supposed is right. Within 0.05 chord of the nose the old mesh's pressure error does not fall with refinement (root mean square 0.028 on Standard, 0.025 on Fine); the new mesh's falls from 0.006 to 0.0001.
- (C): the drag error of the new mesh on Standard is −1.90 % (limit 2.5 %), **the old mesh's is smaller, −1.04 %**: its nose adds 0.0001 of pressure drag, which cancels part of what the coarse layer near the wall misses in friction. **The second half of (C) fails by the letter:** the lowest pressure on Standard is off by −0.00097 with the new mesh and −0.00083 with the old. The clause had no tolerance; at 2° the lowest pressure lies behind the nose, where the two meshes hardly differ.
- The runs of the two separate changes and of 8° are still to come. No decision before they are read.

**Second interim, read 26 December, 03:08** (`flow_c9.out`, `flow_c37.out`, `against_ref_a8.txt`, `lift_cause_a2.txt`):
- 8°, reference on Fine: drag 0.012319 = 0.005225 + 0.007093, lift 1.074896, lowest pressure −3.3967. New on Fine: drag +0.09 %, lift −0.01 %, lowest pressure +0.0006. (A) at 8° waits for the old mesh on Fine.
- 8°, Standard: new −2.3 % in drag, old +1.1 %; lowest pressure new −0.0149, old −0.0054 at a cell and −0.0255 on the parabola through it (the old value depends on where its cells lie). Within 0.05 chord of the nose the new mesh's pressure error is 0.019, the old one's 0.069. As at 2°, the old drag on Standard is the closer one, by errors of opposite sign (pressure drag +11.5 %, friction −6.6 %; new −3.3 % and −1.6 %).
- **The cause of the failed second half of (C).** The lowest pressure at 2° lies at x = 0.095, on a smooth part of the surface. There (x 0.08 to 0.11, upper side) the mean pressure error on Standard is −0.00103 with the new mesh and −0.00055 with the old: the coarser cells shift the pressure by about −0.001 over the whole front part, and the old mesh's corners shift it back by about +0.0004. The corners' shift does not go away with refinement (old on Fine: mean +0.0019, scatter 0.010, jumps between neighbouring cells of 0.029; new on Fine: +0.00005, no scatter). So the old mesh is closer in this one number because two errors cancel, not because it is more accurate there: its scatter on Standard is 0.00044, the new one's 0.00006.
- The clause still failed as written. That is stated to the user with the result; no clause is changed.

**Rule (B), read 26 December, 04:24: met, neither change is left out** (`flow_c35.out`, `flow_c36.out`; 2°, Fine, reference drag 0.009314):

| Mesh | Drag error | Lowest pressure error | Pressure error within 0.05 chord of the nose (rms) |
|---|---:|---:|---:|
| old | +0.57 % | −0.0133 | 0.0251 |
| only the nose interval | +0.28 % | −0.0121 | 0.0115 |
| only the smooth refinement | +0.27 % | +0.0001 | 0.0105 |
| both (new) | +0.09 % | +0.0001 | 0.0001 |

Each change halves the drag error; the pressure at the nose needs both. Still open: (A) at 8° (old mesh on Fine, running), then the sections 0006 and 4412 for (a), (c) and (d).

**Rule (A) at 8°, read 26 December, 04:39: met** (`flow_c10.out`, `against_ref_a8.txt`). On Fine, against the reference (drag 0.012319, lowest pressure −3.3967): old 0.012693 (+3.0 %) and −3.5919 (−0.195), lift −0.5 %; new +0.09 % and +0.0006. The old mesh gets worse when it is refined: drag error +1.1 % on Standard, +3.0 % on Fine.

**Clause (c) of section 4 fails at 8° by the letter:** new and old Fine differ by 2.9 % in drag, the clause allowed 1 %. It was written to catch a new mesh that changes a good answer; here the old answer is the wrong one, by the reference and by the check below. At 2° they differ by 0.5 %. The clause stays as written and is reported as failed.

**A second opinion that shares nothing with the generator** (`jx_check.jl`, `jx_check_a2.txt`, `jx_check_a8.txt`): JXfoil, a panel method with a boundary layer, at the lift of the reference, turbulent from 0.01 chord; its lowest pressure holds within 0.0015 from 160 to 320 panels. Upper side, x 0.002 to 0.05, Fine mesh:

| | 8°: lowest pressure | scatter of Cp about JXfoil's | 2°: lowest pressure | scatter |
|---|---:|---:|---:|---:|
| JXfoil | −3.342 | | −0.7754 | |
| old | −3.592 | 0.076 | −0.7926 | 0.029 |
| new | −3.396 | 0.016 | −0.7792 | 0.0024 |
| reference | −3.397 | 0.016 | −0.7793 | 0.0024 |

The two methods differ from each other by about 0.04 in the mean at 8° and 0.011 at 2°, for every mesh; what the meshes add is the scatter.

**The reference with Standard's cells at 2°, read 26 December, 04:56** (`flow_c34.out`): drag 0.009133 (0.001884 + 0.007250), lowest pressure −0.7803. The new mesh on Standard: 0.009137 (0.001883 + 0.007254), −0.7803. They agree within 0.05 % in drag and in every printed digit of the lowest pressure. So the new mesh's error on Standard (−1.9 %) is that of the cell size: a mesh made in one piece with the same number of cells has it too. The failed half of (C) asks for more than any mesh of this size gives here.

**The clauses of section 4 by one script, 26 December, 04:57** (`clauses.jl`, `clauses.txt`; it reads the run files, nothing is typed in). (b) fails at 8° too: Standard to Fine 2.42 % with the new mesh against 1.91 % with the old, ratio 1.26. With two of four cases failed, "at least three of four" cannot be reached any more. The reason is the one of section 6: the old mesh's two levels share an error, so their difference is small. (d) is met at both angles: the new mesh takes 0.74 of the old one's time on Standard. The one run left out is the old Fine mesh at 2° stopped at 900 s; its repeat (`flow_c2.out`) counts.

**NACA 0006 at 4° and NACA 4412 at 10°, read 26 December, 07:14** (`clauses.txt`, `flow_c6` to `c8`, `c81`, `c11` to `c14`):

| | old, Standard | old, Fine | new, Standard | new, Fine |
|---|---:|---:|---:|---:|
| 0006 at 4°: drag | 0.010616 | 0.009879 | 0.008261 | 0.008446 |
| lowest pressure | −2.8167 | −3.2188 | −3.1175 | −3.1067 |
| 4412 at 10°: drag | 0.016481 | 0.016697, not steady | 0.015621 | 0.016008, not steady |
| lowest pressure | −4.3133 | −4.5584 | −4.3588 | −4.3332 |

- 0006: (b) met, Standard to Fine 2.2 % with the new mesh against 7.5 % with the old; (d) met, 0.62 of the time. On Fine the old mesh's drag is 17 % above the new one's (0006 is excepted from (c), because the old nose has a 50° corner).
- 4412: (d) met, 0.65 of the time. **Both Fine runs were stopped by my time limit of 1,800 s**, so (a), (b) and (c) are open there. The app allows this mesh 7,200 s.

**The repeat, written before it runs:** the new mesh, 4412 at 10°, Fine, with the app's limit of 7,200 s and the history kept (`flow_long.jl`, `flow_c15.out`). Steady: (a) is met for every run of the test. Not steady: (a) fails; the history then shows whether the run still falls or swings, and the same case on the old mesh decides whether the new mesh is the cause (the old one did not settle in the same time either). The old mesh is not repeated otherwise: (b) can no longer be met whatever it gives, and (c) already fails at 8°. The run may hold the graphics card longer than the 30 minutes of the sharing rule; only my own jobs wait for it.

**The second opinion on these two sections, 26 December, 07:16** (JXfoil at the lift of the new Fine mesh, turbulent from 0.01 chord; `jx_check2.jl`, `jx_check_0006.txt`, `jx_check_4412.txt`, `jx_drag.jl`, `jx_drag.txt`; its drag holds within 0.1 % from 160 to 320 panels):

| Fine mesh | JXfoil's drag | new | old |
|---|---:|---:|---:|
| 0006 at 4° | 0.008560 | 0.008446 (−1.3 %) | 0.009879 (+15 %) |
| 2412 at 2° | 0.009574 | 0.009322 (−2.6 %) | 0.009367 (−2.2 %) |
| 2412 at 8° | 0.010599 | 0.012330 (+16 %) | 0.012693 (+20 %) |
| 4412 at 10° | 0.013977 | 0.016008 (+15 %), not steady | 0.016697 (+19 %), not steady |

- 0006 decides clearly for the new mesh: the old one's nose adds about 0.002 of pressure drag.
- At 8° and 10° the two methods differ by about 15 % whatever the mesh; JXfoil's drag is no yardstick for a few per cent there. The new mesh is nearer to it in three of the four cases, the old one at 2412, 2°, by 0.5 % of the drag.
- Pressure on the front of the upper side, scatter about JXfoil's: 4412 Fine 0.028 new, 0.081 old. On 0006 it says nothing (0.040 and 0.046): JXfoil has only nine points on that short nose.

## 7. The reading, 26 December, 08:10

**The repeat:** 4412 at 10°, new mesh, Fine, with the app's limit: STEADY after 672 steps and 2,588 s; lift, drag and lowest pressure are the ones of the stopped run in every printed digit (`flow_c15.out`). So the stopped run had its result and lacked only the strict criterion.

| Rule | Result |
|---|---|
| (a) every new run steady | **met**, 9 of 9 |
| (b) smaller step from Standard to Fine in 3 of 4, none above 1.2 times | **failed**: larger on 2412 at 2° and 8° (1.24 and 1.26 times), smaller on 0006 (0.29); 4412 has no steady old run to compare with |
| (c) Fine within 1 % of the old Fine | **failed** at 2412, 8° (2.9 %); met at 2° (0.5 %); 0006 excepted; 4412 differs by 4.1 % from the old run, which was not steady |
| (d) time at most 1.3 times | **met**: 0.62 to 0.74 |
| (A) closer to the reference on Fine | **met** at 2° and 8° |
| (B) neither change makes the drag worse | **met** |
| (C) Standard: drag error at most 2.5 % | **met** (1.9 %) |
| (C) Standard: lowest pressure not further off than the old one | **failed** by 0.00014 |

**What the three failures have in common:** they compare with the old mesh as if it were right. (b) rewards two levels that share an error, (c) forbids a result that differs from a wrong one, (C) compares with a number that is close because two errors cancel. The reference, which uses neither change, and JXfoil, which shares nothing with the generator, both say that the new mesh is the better one: drag on Fine within 0.09 % of the reference (old 0.6 and 3.0 %), on 0006 1.3 % from JXfoil (old 15 %).

**Decision.** By the letter the rules say "not adopted, and the cause is found first". The causes are found; I do not turn a failed rule into a passed one. The change is committed and pushed on its own branch, `low-speed-mesh`, where it is the default of the app. Whether `main` takes it is the user's decision, with these failures in front of them. I recommend it.

**What Standard still misses:** about 2 % of the drag, from the cell size; a mesh made in one piece with the same cells misses the same.
