# Review K: do the wall nodes of the low-speed meshes lie on the section? (plan item LOW-4)

2 January 2027, 04:57 to 05:30 Madrid time (machine clock). Reviewer K, who built none of it. No flow was computed.

Reviewed: `validation/wall_nodes_20270102/` (PLAN.md, REPORT.md, measure.jl, results/) and commit af677d7 on branch `wall-nodes` (worktree `TEMP_DELETEABLE/wn1`, one commit on main 8b8047f). My scripts and their output are in `K/`: `check_k.jl` (`out1.txt` to `out4.txt`), `compare_k.jl`, `test_committed.txt`, `test_guard.txt`.

## Verdict: ACCEPT WITH CHANGES

The geometric claim is true, also for sections and settings the author did not use. **The commit must not be merged as it is: with it, Airfoil Lab refuses to run its low-speed solver at all (K1).**

## 1. The four questions

**1. Is the claim true? Yes.** I computed the distance in my own way: my own file reader, my own cubic pieces, and the nearest point searched over the whole curve, without following it from node to node. I built 24 single-section meshes from 16 combinations of section and setting that the author did not use, and one main section with a flap. The largest distance is 1.3e-16 chord (2.5e-16 with the flap); the rule allows 1e-10. The nodes are in order along the curve and the end nodes lie exactly on the end points of the file.

The author's `app_mesh` is the app's mesh. I let the app's two real workers build two of these meshes ("Create mesh" mode); all 385 and 769 wall nodes agree bit for bit.

**2. Is the check circular? Partly, and REPORT.md says half of it.** The check does not compare the mesh with itself, but it takes its curve from the same file and the same function (`_cr_eval`) as the mesh maker. It therefore sees nodes that were moved off the curve. It cannot see a wrong curve.

I replaced that function by straight lines between the file's points, in my own process only. All the checks against the curve still gave at most 9.1e-16, while the nodes were up to 1.7e-3 chord off the true curve (35-point file). One check of the test does catch it: the section drawn in the app, compared with its definition (1.7e-5 against the limit 1e-6). So the test as a whole is not blind, but this rests on a single section with a thick edge.

The curve does belong to the section asked for. The distances from the definition are in section 2. Controls are right too: the nodes behind the hinge, turned back by the angle asked for, lie within 1.8e-9 of the unturned section (three sections, +20, -25 and +35 degrees).

**3. Can the test fail? Yes. Is a mesh kind missing? One, and two kinds of wall nodes.** See K4.

**4. Is REPORT.md supported by the files?** Every figure but one is. One stated cause is wrong (K2), one figure has no stored output (K5), and one large distance is missing (K3).

## 2. What I recomputed

| Claim | Author | Mine | Result |
|---|---|---|---|
| Closed edge, off the curve | 1.0e-15 | 7e-17 (other sections; the author's function gives up to 1.0e-15 on them) | reproduced; the author's figure is the rounding of the author's own search |
| Thick edge, and with a plate | 1.1e-15 | 1.1e-16 | reproduced |
| Control, closed and thick edge | 9.6e-16 | 1.3e-16 (hinge 0.60, 0.70, 0.80, 0.85; +35, +10, +30, -25) | reproduced |
| Several elements | 1.4e-15 | 2.5e-16 (15 % section, flap at 38 degrees) | reproduced |
| A node moved by 1e-9 is found | 1.0e-9 | 1.00e-9 at six nodes, edge and nose included; 2e-10 is found too | reproduced |
| Midpoints, 7.2e-5 | 7.2e-5 | not recomputed; the committed test, which I ran, only asks for more than 1e-6 | read in `results/midpoint.txt` |
| NACA 0012 and 2412 by number, off the formula, 1.8e-10 | 1.8e-10 | 1.9e-10 between the file's points (0012) | size reproduced, **cause wrong** (K2) |
| Drawn section, off its definition | 3.3e-7 | 3.30e-7 | reproduced; no output was stored (K5) |
| The committed test passes | not stored | 78 of 78, 4 min 7 s | passes |

Distances from the definition that the author lists as "not measured", or does not list:

| Section | Off the definition (chords) |
|---|---|
| File of 35 points with 4 decimals, closed edge | **5.9e-4, at x 0.002** |
| File of 161 points with 6 decimals, edge 1.5 % thick | 3.6e-6 at the nose |
| 3 % thick section, file of 301 points | 3.3e-6 at the nose |
| NACA number with a control turned (2412, 6409, 4415), ahead of the hinge | 2e-7 to 3e-7 on Standard, 6e-7 on Fine (6409) |
| NACA 0003 and 6409 by number | 7e-10 and 2.4e-9 |

## 3. Findings, the most serious first

**K1. Serious, blocks the merge: the app refuses its own solver.** The commit changes the help text in `solvers/pbcav_s1030/src/pbcav/knobs.jl:235`. The app keeps a checksum of every solver file, and `apps/airfoil_web/manifests/lowspeed_snapshot_manifest_s1030.toml:26` still has the old one (6de014f4...; the file is now d4041b36...).
- Shown: `_lowspeed_snapshot_check()` and `_lowspeed_ch_snapshot_check()` both answer "has modified solver files (src/pbcav/knobs.jl); refusing to run". Every low-speed run and every "Create mesh" calls one of them (`lowspeed_backend.jl:430, 453`; `lowspeed_ch_backend.jl:261, 281`).
- The existing test `tools/tests/pbcav_snapshot_guard.jl` fails on this commit (`K/test_guard.txt`). The new test does not notice, because `app_mesh` goes round the guard.
- Cure: update the checksum (and the manifest's revision note), then run the guard test and the whole low-speed and app groups before merging. Or leave the help text out.

**K2. Wrong statement: "the decimals of the file" (REPORT.md:23).** The file holds 4,097 points with 17 digits (`lowspeed_ch_backend.jl`, `_lowspeed_ch_geometry`), and they lie on the formula to 6e-15. The 1.8e-10 is the curve between the points, as in the rows below it. REPORT.md:33 says honestly that the causes are a reading and not measurements, but this one should be corrected.
- Related: the figure for 2412 is small only because no node falls next to x = 0.40. There the curve itself is 2.4e-8 off the formula (7.4e-8 for 4415).

**K3. Missing: the outline of several elements is not the section (REPORT.md:12 and the second table).** `element_outline` smooths the points it is given. With the tolerance of the test (2e-5) the points lie up to 9.8e-5 off the outline; with the default tolerance (1e-4), up to 4.4e-4. That is more than the 7.2e-5 for which mesh 5 is called "not met". The smoothing is intended and described in the code, but a reader of the row "1.4e-15, met" will not expect it. Add a row to the second table.

**K4. The test does not cover everything the headline claims ("every wall node of every mesh", REPORT.md:5).**
- Missing mesh kind: meshes drawn along the panel method's streamlines, an option on the page for thick edges (marked "development"). I measured four (Standard, Fine, the looser admission rule, with a plate): at most 6.8e-17, and no wall node moves. The claim holds, but the test does not guard it.
- Missing wall nodes: those on the thick edge's base and on the Gurney plate (`pbcav_wall_nodes.jl:31` takes only the section's side). I measured them: on a straight line to 4.3e-16 and 1.4e-16, and the plate has the height asked for.
- The app's small mesh for its own tests ("smoke") is not covered either; on the closed edge it is good to 3e-17.
- "Airfoil Lab" also has transonic, cavitation and lattice meshes, which nobody measured here. The headline and the commit message ("all meshes of Airfoil Lab") should say "low-speed".
- Suggested: one check of a closed-edge NACA file against its formula (limit 1e-6), so that the protection against a wrong curve does not rest on the drawn section alone; and the base nodes in `wall`.

**K5. Small: the record of the test.** All three stored test runs (`results/test1.txt` to `test3.txt`) end with a failure or an error; that they were mistakes of the test itself is true. The file was changed at 04:42:17, after the last stored run, and no passing run was stored. The figure 3.3e-7 (REPORT.md:26) is in no stored file. Both are right (section 2). Store a passing run; mine can serve (`K/test_committed.txt`).

**K6. Small: wording.**
- REPORT.md:17, "The app always asks for `curve`": only for thick edges. Closed-edge meshes are not refined at all, and the setting stays at `midpoint` with no levels. The test's condition is the right one; the sentence is not.
- REPORT.md:28, "Not measured: a file with few points": the size deserves a number, because it can be larger than anything else here (5.9e-4 in my example). The app could warn about such files.
- REPORT.md:3 gives the end as 04:50, but the file was last written at 04:45:01.

The order "plan first, then measurement" agrees with the file times (04:07:48 and 04:09:11), and the plan is unchanged since its commit. REPORT.md says openly that only the file times show this.

## 4. Not checked

- The midpoint figure 7.2e-5 itself, and the size in the knob's new help text that rests on it.
- Sections from the online catalogue, and the NASA file of NACA 0012, which a request can no longer reach.
- Three elements (I did two), and the triangles between the elements.
- Whether other tests besides the guard test fail because of K1.
- Mesh quality: only the place of the wall nodes was judged.

My first run marked closed edges as "not in order along the curve". That was a fault of my check (the first and last node coincide there); `out2.txt` has the corrected run.
