# Mesh-refinement checks of delivered numbers: laminar section and hydrofoil

Written 2027-01-01 11:31 (machine clock, Madrid zone), before any flow run. User, 1 January 2027: "do the independent reviews and mesh-refinement checks first". Audit of 30 December, section 6, item 2: no delivered number has a valid mesh family. Standard: `../mesh_review_20261212/STANDARD_V2.md` (rows V1 to V6, V14, W2, S4, Table 1.8a).

## Meshes
One smooth map through the app's Fine mesh (127,232 cells), read off at other cell counts (`family.jl`): **c** 56,212, **m** 127,232 (the app's Fine mesh itself, node for node), **f** 287,616, **x** 645,120 cells; factor 1.5 in every interval. Checked on the processor (`check_family.jl`, `results/mesh_*.txt`): intervals within 3.4 % of the factor (standard: 5 %), growth 1.187 / 1.120 / 1.078 / 1.052 (= power 1/r within 0.1 %), no folded cell, every wall node on the section's curve.
Known departures from the standard: 320 wall cells a side on m (S8 asks 400 on the delivered level), wall interval up to 0.8 % chord in mid-chord (S8 asks 0.2 % where transition may lie). **s** = the app's Standard mesh (73,728 cells), not of the family, run beside it.

## Cases (solver: public main 73f5227, worktree mf1, SST, steady march, app's settings)
| name | section | condition |
|---|---|---|
| N4 | NLF(1)-0416 | Re 4e6, 4 degrees, transition predicted, N = 9 (the app's default) |
| N4g | same | the same with the two stations held at N4's reading on m: the mesh error without the transition reading |
| H3, H5, H1 | hydrofoil C97 | conditions 3, 5, 1 at the angle of the stored middle run, Re as stored, turbulent from 0.01 chord |
Pairs on m, all else equal: first cell halved (row W2), trailing-edge interval divided by 3 (row S4); for N4g and H3. Stopping limit 100 times tighter on m for N4g and H3 (row V5).

## Roles and rules
- The delivered value is m's (Fine is what the app and the hydrofoil table deliver). Its uncertainty by procedure A on c, m, f: order p, extrapolated value, U(m) = 1.25 |f_m - f_ext|; oscillating: half the spread of the three times 1.25; p outside 0.5 to 2.1: not in the asymptotic range, U = 3 |f_m - f_f|, and the row is NOT MET. If x fits on the card (10 GB) it is run for N4g and H3 and tests the prediction made from c, m, f.
- **R1, "mesh-converged on Fine":** U(m) within Table 1.8a: drag 1 count (friction and pressure each), lift 0.2 %, moment 0.0005, lowest pressure 1 %, transition 0.01 chord. Per quantity: MET or NOT MET.
- **R2, hydrofoil:** the published margin at the required lift stays positive by more than U of the lowest pressure at conditions 3, 5, 1.
- **R3, pairs:** neither pair moves drag by more than 1 count or lift by more than 0.2 %.
- Every run must end STEADY; a run that does not is reported and its family is open.
- Changes at fixed lift are formed with the slopes of the stored runs at +-0.25 degrees.
**Can a correct solver meet them?** The December study had drag within 0.09 % of a finer reference on Fine for NACA 2412 at 8 degrees and 2 % on Standard, so one count (1.4 %) is within reach on m. Lift 0.2 % is not known.
**Expected:** R1 met for drag and lowest pressure (0.7), for lift missed on N4 because the station moves (0.5); R2 met at all three (0.8); R3 met (0.7).

**Added 2027-01-01 12:10, before its run:** case **H2**, hydrofoil C97 at condition 2 (-0.345 degrees, Re 9.567e6, turbulent from 0.01 chord, levels s, c, m, f). Review D found that condition 2, not 3, has the least room (0.0097 at +0.25 degrees). Rules R1 and R2 as for H3, H5 and H1. Run by `run_more.sh` after `run_all.sh` has ended.

## Readings (interim, 2027-01-01 13:36; H1, H2, the pairs and level x are still to come)
| case | quantity | c | m (Fine) | f | limit value | U(m) | R1 |
|---|---|---:|---:|---:|---:|---:|---|
| H3 | drag, counts | 72.91 | 72.80 | 72.89 | (oscillating) | 0.07 | MET |
| H3 | lowest pressure, upper | -0.31772 | -0.31708 | -0.31675 | -0.31640 | 0.00085 | MET |
| H5 | drag, counts | 72.85 | 72.75 | 72.85 | (oscillating) | 0.06 | MET |
| H5 | lowest pressure, upper | -0.31750 | -0.31686 | -0.31654 | -0.31618 | 0.00086 | MET |
| N4 | drag, counts | 69.87 | 65.81 | 63.98 | 62.47 | 4.18 | NOT MET |
| N4g | drag, counts | 69.30 | 65.81 | 64.40 | 63.43 | 4.24 | NOT MET |
| N4g | lift | 0.93810 | 0.93888 | 0.93941 | 0.94055 | 0.00208 | NOT MET (0.00188 allowed) |

- **Hydrofoil, R2 MET at conditions 3 and 5.** Margin at the required lift 0.01294 and 0.01316 on Fine; less U 0.01214 and 0.01236; at the limit value 0.01357 and 0.01380. Lift, moment and both lowest pressures move by less than their limits, but lift has order 0.3 and is NOT MET by the letter. The total drag is steady because two errors cancel: on Fine the pressure drag is about 0.4 counts too high and the friction about 0.9 too low; both parts are NOT MET.
- **Laminar section, R1 NOT MET for drag.** Fine has 3.8 % (stations held) to 5.4 % (stations predicted) too much drag, all of it pressure drag: 26.84 / 23.08 / 21.49 counts, limit 20.35. The Standard mesh's total is within 0.2 to 2 % by cancelling errors: friction 1.2 counts too low, pressure drag 1.2 too high.
- My expectation "R1 met for drag" (0.7) was wrong for the laminar section.

## Where the laminar section's extra pressure drag comes from (written 2027-01-01 13:38, before the runs)
`where_drag.jl N4g 4`: the pressure drag of m is 1.58 counts above f, and 1.54 of it sits on the upper side between the nose and 0.2 chord (c: 5.35 and 5.07). The rest of the section agrees within 0.1 count a part. The Standard mesh has the nose's pressure drag within 0.1 count of f's although its wall intervals there are those of c: the interval along the wall is not obviously the cause.
**Test (case N4gd, conditions of N4g, `run_dir.jl`):** m refined 1.5 times in one direction only: **t** along the wall (172,672 cells), **n** away from it (191,744), **k** along the wake (145,408). f is all three together.
**Reading:** each run's pressure drag against m's 23.08 counts, as a share of f's change (-1.58). A direction that gives at least half of the change is the one the Fine mesh is to be improved in; if none does, the directions act together and the whole mesh is the lever. Sum of the three changes within 0.3 counts of f's, or the split does not hold.
**Expected:** n gives more than half (0.65), t less than a third (0.6), k under 0.1 count (0.9).

**READ 2027-01-01 14:12 (N4gd):** pressure drag t 23.17, n 21.36, k 23.14 counts (m 23.08, f 21.49); changes +0.09, -1.71, +0.06, sum -1.56 against f's -1.58: the split holds. **The height of the cells away from the wall causes the whole error** (n: 108 % of f's change); along the wall 640 cells are more than enough here. Friction likewise: n 42.89, f 42.91, t and k unchanged (42.75, 42.74). Expectations met.
Reason (`nose_normal.jl`): outside the thin layer at the wall, Fine and Standard have the same cell heights (growth 1.12 everywhere: 0.0011 chord at 0.01 above the nose). Fine is finer only along the wall and in the first cell.

## Candidates for a better Fine mesh (written 2027-01-01 14:12, before the runs)
`regrow.jl`: the same mesh with its rows placed anew: growth 1.12 up to 1e-4 chord, slow growth up to 0.15 chord, faster beyond (at most 1.21 in the wake, 1.20 elsewhere).
| name | growth near the section | cells along the wall | rows | cells (m: 127,232) |
|---|---|---|---:|---:|
| g8 | 1.08 | 640 | 156 to 158 | 140,000 |
| g6 | 1.06 | 640 | 180 | 161,000 |
| g6s | 1.06 | 512 | 180 | 130,000 |

**Runs:** N4g and H3, settings as before (`run_grow.jl`). **Rule, the cheapest that meets all of it goes on to the second stage:**
- N4g: drag within half of m's error of the limit value, |drag - 63.43| <= 1.19 counts (n has 0.82, so a correct mesh can meet it);
- H3: lowest pressure at least as near to its limit value -0.31640 as m's (0.00068); pressure drag and friction each at least as near to their limits (10.83, 62.42) as m's (0.43, 0.89), 0.1 count allowed;
- at most 15 % more cells and 30 % more time than m; the app's own mesh checks pass.
**Second stage, before any change of a default:** N4 with predicted transition, H1, a section near its largest lift, and NACA 2412 at 8 degrees against December's reference mesh.
**Expected:** g8 and g6 meet the drag rule (0.8, 0.9); g6s too (0.6); g6 misses the rule on cells by construction and is run to show what 1.06 gives.

**READ 2027-01-01 14:40 (g8 on N4g): fails, worse than Fine.** Drag 67.28 counts (m 65.81, limit 63.43), pressure drag 24.50 (m 23.08, n 21.36). g6 and g6s stopped unread: they have the same rows beyond 0.15 chord.
**My explanation was wrong in its place.** g8 has n's cells from 1e-4 to 0.1 chord and coarser ones than m beyond 0.15 chord; the error rose by half. So the error is made in the outer flow, not at the nose. It shows at the nose because that is where a small turn of the oncoming flow acts: 1.6 counts at a lift of 0.94 are a turn of 0.01 degrees. That also fits the hydrofoil, where the lift is five times smaller and the error is small.
**Next runs (N4g, `candidates.jl`):** o8 = m up to 0.15 chord, growth 1.08 beyond (150,528 cells); b7 = growth 1.07 from 0.05 to 3 chords, 1.20 beyond (134,400); b7w = the same up to 10 chords (145,152).
**Expected:** o8 within 0.4 counts of n's pressure drag (0.75); b7 and b7w at most 22.2 (0.65, 0.7). If o8 misses, the explanation is wrong again and no candidate goes on. The rule for a candidate is the one above.

**READ 2027-01-01 14:58 (o8, b7, b7w on N4g): all three expectations met.**
| mesh | cells | drag, counts (limit 63.43) | error | pressure drag | friction | time |
|---|---:|---:|---:|---:|---:|---:|
| m (Fine today) | 127,232 | 65.81 | 2.38 | 23.08 | 42.74 | 149 s |
| n (all rows finer) | 191,744 | 64.25 | 0.82 | 21.36 | 42.89 | 353 s |
| o8 | 150,528 | 64.40 | 0.97 | 21.68 | 42.72 | 212 s |
| b7 | 134,400 | 64.54 | 1.11 | 21.84 | 42.70 | 133 s |
| b7w | 145,152 | 63.95 | 0.52 | 21.25 | 42.70 | 157 s |

o8 is 0.33 counts from n (0.4 expected): the cells from 0.15 chord outwards cause the error. b7 and b7w meet the drag rule (1.19).
**Pairs, first cell halved (R3, PLAN's pair W2):** N4gwall drag +0.53 counts, lift -0.04 %: met. H3wall drag +0.66, lift -0.45 %: lift NOT met (0.2 %).
**Next (written before the runs):** b7 and b7w on H3, and a cheaper form of b7w, **b7s** (512 cells along the wall, 104 along each wake, 162 rows, about 117,000 cells), on N4g and H3, because t showed the 640 cells to be more than enough on N4g. Rule as above. Expected: b7 and b7w meet it on H3 (0.75); b7s meets it on N4g (0.6) and on H3 (0.5).
**Second stage, one change before any run of it:** NACA 2412 at 8 degrees drops out: with its blunt edge it gets the C+H mesh, which has other rows. In its place NACA 0012 with a sharp edge, Re 6e6, turbulent, at 0, 10 and 15 degrees, on Fine today and on the candidate, against NASA's two codes (the reference values of `Validation/low_speed/naca0012_nasa_codes_sst`).

## Second stage: rules (written 2027-01-01 15:08, before any of its runs)
The candidate that passes the first stage (the cheapest) is run on five flows beside m (Fine today), settings as before (`run_second.sh <candidate>`).
| case | flow | meshes | rule for the candidate |
|---|---|---|---|
| N4b | NLF(1)-0416, 4 deg, Re 4e6, transition predicted | candidate (m, f on file) | drag within 1.0 count of f's 63.98 (m: 1.83 away); both transition stations within 0.01 of f's |
| H1b | hydrofoil condition 1 | candidate (m, f on file) | drag within 0.5 counts of the limit 81.31 (m: 0.15), lowest pressure within 0.001 of -0.50362 (m: 0.0007), lift within 0.2 % of f's |
| N16 | NLF(1)-0416, 16 deg, Re 4e6, transition predicted | m, candidate, f | lift and drag not farther from f's than m's, 0.1 % and 1 % allowed |
| T00, T10, T15 | NACA 0012 with a sharp edge, Re 6e6, turbulent, NASA's free-stream turbulence | m, candidate; f at 10 deg | drag inside the range of NASA's three programs widened by 2 % (0: 0.00792 to 0.00825, 10: 0.01211 to 0.01278, 15: 0.02143 to 0.02321); at 10 deg drag and lift not farther from f's than m's |
All runs end steady; time at most 1.3 times m's summed over the cases.
Why not "nearer to NASA than m": m has 0.01247 at 10 deg against NASA's mean 0.01247, and refinement lowers our drag there, so a better mesh may well be farther from the mean.
**Expected:** N4b 0.75, H1b 0.8, N16 0.7, T 0.8; all of them 0.45.

**Which sections are touched (read on the processor, 2027-01-01 15:10).** Cell height over distance at 0.1 to 3 chords above the nose: sharp edge, Standard 0.111 to 0.120, Fine 0.110 to 0.119, b7w 0.067 to 0.076; blunt edge (C+H mesh), Standard 0.091 to 0.099, and Fine is that mesh with every cell halved in both directions, so about 0.05. The Fine mesh of a blunt-edged section does not have this fault; the sharp-edged one has it, and so do both Standard meshes, where other errors partly cancel it.
The rows are built into the solver as the option PB_MESH_REMAP_ZONES (branch outer-rows, 4203d8a, off; default meshes bit for bit the same on Fine, Standard and the stall mesh; its b7 and b7w lie within 0.05 cell heights of regrow.jl's).

**Pairs, edge interval / 3, READ 2027-01-01 15:19:** N4gedge lift +0.08 %, drag +0.14 counts; H3edge lift +0.11 %, drag +0.04: both met.
**Tight limits:** H3tight and N4gtight did not start: a factor of 0.01 puts the turbulence limit (1e-9) on the floor of the solver's own line solve. Repeated with 0.02 (2e-8 and 2e-9) as H3tight2 and N4gtight2; the rule stays the same.

**READ 2027-01-01 15:36 (b7s on N4g): meets the drag rule, expectation met.** 116,640 cells (8 % fewer than Fine), drag 63.42 counts against the limit 63.43 (error 0.01; rule 1.19), pressure drag 20.61 (limit 20.35), friction 42.81, 257 steps, 192 s with the processor under load (m 149 s, b7w 157 s). Part of that closeness is luck: with fewer cells along the wall the friction rises by 0.11 and the pressure drag falls by 0.64 against b7w. Its time is 1.29 times m's, just inside the 30 % allowed, but it was taken under load: it has to be timed beside m on a quiet machine before it is chosen.

**READ 2027-01-01 16:02 (H3x, 645,120 cells, 1,505 steps, 2,503 s): what c, m and f predicted for a fourth mesh came true.**
| quantity | predicted | found | change f to x | miss as a share of it |
|---|---:|---:|---:|---:|
| lowest pressure, upper | -0.31659 | -0.31655 | 0.00020 | 0.2 |
| pressure drag, counts | 10.894 | 10.901 | 0.093 | 0.08 |
| friction, counts | 62.115 | 62.124 | 0.223 | 0.04 |
| lift | 0.18993 | 0.18988 | 0.00015 | 0.3 |
| moment | -0.06060 | -0.06058 | 0.00005 | 0.4 |

So the limit values of both drag parts stand, and with them the total's: 10.83 + 62.42 = 73.25 counts. **The total's U(m) of 0.07 counts above is too small:** it came from three values that differ little because two errors cancel (72.91, 72.80, 72.89; x gives 73.02). From the parts Fine is 0.45 counts (0.6 %) too low, U = 1.25 x 0.45 = 0.56 counts. R1 for the total stays MET (1 count). The same holds for H5. Lift creeps with order 0.3 and has no proven limit value; from f to x it moved by 0.08 %.

**READ 2027-01-01 16:12 (b7, b7w, b7s on H3): all three meet the accuracy rule, b7w alone also the cost rule.**
| mesh | cells | against m | lowest pressure, distance from -0.31640 (m 0.00068) | pressure drag, from 10.83 (m 0.43) | friction, from 62.42 (m 0.89, 0.1 more allowed) | steps | time, H3 (m 143 s) | time, N4g (m 149 s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| b7 | 134,400 | +6 % | 0.00064 | 0.20 | 0.93 | 176 | 202 s, 1.41 | 133 s, 0.89 |
| b7w | 145,152 | +14 % | 0.00063 | 0.16 | 0.93 | 162 | 132 s, 0.92 | 157 s, 1.05 |
| b7s | 116,640 | -8 % | 0.00062 | 0.19 | 0.89 | 497 | 258 s, 1.80 | 192 s, 1.29 |

- b7s needs three times as many steps on H3 and is out by time. b7 misses the time rule by the letter; its 202 s were taken while the processor was busy, and on a quiet machine it would probably pass. I do not repeat it: its drag error on N4g (1.11 counts) is only 0.08 inside the rule and twice b7w's (0.52). **b7w goes on to the second stage.**
- **The total drag of the hydrofoil moves away from its limit:** 72.49 counts against 72.80 on m, limit 73.25. Until now too much pressure drag hid part of the missing friction. What remains is the friction, 0.9 counts (1.5 %) too low on m and on all candidates: it comes from the cells along the wall and next to it, which these rows do not change (first cell halved: +0.66 counts).
- Expected: b7 and b7w meet it (0.75): by accuracy yes. b7s 0.5: no, by time.

**Stopping limits 50 times tighter, H3 (H3tight2), READ 2027-01-01 16:49:** 414 steps instead of 157; lift, drag, pressures and moment the same to every printed digit. Met. N4gtight2 is still to come.

**READ 2027-01-01 17:21 (N4gx, 645,120 cells, 1,320 steps, 1,930 s; N4gtight2; H2):** drag 64.03 counts (pressure drag 21.09, friction 42.94), lift 0.93946; review F had foretold 63.84. So the limit 63.43 above is too low. Its three values have order 2.21 (pressure drag 2.12), outside the range of the standard; with the fourth mesh the limit is about 63.7 (63.3 with order 1, 63.9 with order 3.3). **Fine has about 2.1 counts (3.3 %) too much drag here, not 2.38, and "3.8 to 5.4 %" was no range of the mesh error:** the 5.4 % held a shift of the transition stations. Limits 50 times tighter change no printed digit (N4gtight2): met. H2 (condition 2): c, m, f give 74.68, 74.52, 74.58 counts, as H3 and H5.

## After review F (ACCEPT WITH CHANGES, `memory/project_docs/_records/2027-01-01_reviews/REVIEW_F.md`), written 2027-01-01 17:21, before the runs
Corrections: -0.45 % above is -0.44 %. b7 and b7s fail the app's mesh checks (growth 1.232; outlet cells 1,066 times longer than high) and were out by the plan's own rule, whatever their time. The pair "first cell halved" also raised the growth from 1.1201 to 1.1264 and all cells off the wall by 4.6 %: it does not measure the wall cell alone. H1's limit 81.31 has order 3.81; the sum of its parts is 81.48. The second stage of 15:08 is withdrawn: it had run nothing.
**The option is built anew** (0ed22e8): heights of the cells against the mesh's own in zones of distance, rows read off the finished nodes by splines. z1 = 0.6 from 0.1 chord, 1 again from 4 chords on (162 rows, 145,152 cells, +14 %); z2 = 0.5 from 0.1 to 3 chords (170 rows, +20 %). Both pass every mesh check on NLF(1)-0416, NACA 0012, the 66(mod) section and C97, where Fine as it is fails the check on the growth (1.2045, limit 1.2), so that the app refuses it.
**First stage again, through the option** (`../wall_omega_20270101/run_wall.sh`, cases N4g_rows, H3_rows, and with the corrected wall N4g_both, H3_both): pressure drag on N4g within 0.5 counts of 21.0 (m 23.08; b7w 21.25); H3 lowest pressure and pressure drag not farther from the limits (-0.31640, 10.83) than m's; all mesh checks pass; cells times steps at most 1.3 times m's. Expected: z1 21.3, z2 21.1 (0.8).

**READ 2027-01-01 17:34, H2 (condition 2, the one with the least room at +0.25 degrees; `read_family.jl H2`, `read_margin.jl`):** R1: total drag 74.68 / 74.52 / 74.58 counts (c, m, f), MET; friction 61.78 / 62.40 / 62.75, limit 63.20, U(m) 1.00, MET at the limit allowed; pressure drag order 2.44, NOT MET by the letter (U 0.87 counts); moment and both lowest pressures MET; lift by 0.0001 a step without an order, NOT MET by the letter as on H3 and H5. **R2 MET:** margin at the required lift 0.01285 on Fine, less U 0.01247, at the limit value 0.01315. With H3, H5 and H1 the published margin stands at all four conditions checked. Fine's friction is low by 0.8 counts here too (the wall treatment, `../wall_omega_20270101/PLAN.md`).

**READ 2027-01-01 21:02, first stage through the option (N4g_rows, H3_rows):** counts; the limits are 21.0 and 10.83 in pressure drag, -0.31640 in the lowest pressure.
| mesh | cells | N4g pressure drag | N4g total | H3 pressure drag | H3 lowest pressure | cells x steps against m, N4g / H3 | mesh checks |
|---|---:|---:|---:|---:|---:|---|---|
| m (Fine) | 127,232 | 23.08 | 65.81 | 11.27 | -0.31708 | 1 / 1 | growth fails (1.2045) |
| z1 | 145,152 | 21.42 | 64.13 | 11.05 | -0.31705 | 0.98 / 1.14 | all pass |
| z2 | 152,320 | 21.13 | 63.84 | 11.00 | -0.31704 | 0.97 / 1.48 | all pass |

**z1 meets every rule. z2 is out by cost on H3 (1.48, allowed 1.3).** Expected 21.3 and 21.1: found 21.42 and 21.13. z1 goes on. On H3 the total drag moves away from its limit as foretold (72.80 to 72.55, limit 73.25): the friction is still too low.

## Second stage for z1 (written 2027-01-01 21:02, before any of its runs; replaces the one withdrawn after review F)
Same code as the first stage (wo1, 0ed22e8), the option itself, the app's settings. Reference on every case: f, the whole mesh 1.5 times finer (287,616 cells). Its own error far from the wall is about as large as z1's (N4g: 0.45 and 0.42 counts above the limit), so z1 is judged by its distance from f beside m's distance from f, not by a window around one value.
| case | flow | why |
|---|---|---|
| N4, N10, N14, N16 | NLF(1)-0416, Re 4e6, transition predicted (Ncrit 9), 4, 10, 14, 16 degrees | the laminar section up to its largest lift |
| S6, S10 | S805, Re 1e6, Ncrit 9, 6 and 10 degrees | a second laminar section, low Reynolds number |
| L1 | NLF(1)-0416, Re 1e6, Ncrit 5, 1.4 degrees | transition by laminar separation |
| F4 | NACA 65-415 with its flap down 15 degrees, Re 2.2e6, Ncrit 9, 4 degrees | a control with a sharp edge |
| T00, T10, T15 | NACA 0012, sharp edge, Re 6e6, turbulent, NASA's free stream | turbulent section |
| H1 | hydrofoil condition 1, turbulent from 1 % | pressure margin |
| C12 | NLF(1)-0416, Re 4e6, 12 degrees, Ncrit 9, with the stall correction | the option the app offers |

**Rules** (d = distance of z1 from f, e = distance of m from f):
1. all mesh checks pass on every section; z1 settles wherever m and f do;
2. pressure drag d <= the largest of e/2, 0.5 counts, 2 % of f's; 3. total drag d <= the larger of e and 1 %; 4. lift d <= the larger of e and 0.2 %; 5. lowest pressure d <= the larger of e and 0.5 %; 6. transition stations d <= the larger of e and 0.01;
7. cells times steps, summed over all cases, at most 1.3 times m's;
8. worth it: over N4, N10, S6, L1 and F4 the mean distance of the total drag from f's at least halved.
A case whose f does not settle gives no verdict and is named. The stored rows of the first stage meet 1 to 7 (checked). Not run: the march in time (same mesh, same equations; the steady answer is its end), Spalart-Allmaras (not in the app).
**Expected:** rules 1 to 7 on all cases 0.55 (weakest: N16 and S10, near the largest lift); rule 8 0.7. If a rule fails, Fine stays as it is and the option stays off.

## Second stage for z1, interim readings (written 2027-01-02 00:11; stopped on the user's word, ten of thirteen flows are left)
| case | mesh | cells | steps | time | lift | drag, counts | pressure drag | lowest pressure, upper | stations |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| N10 | m | 127,232 | 396 | 325 s | 1.54791 | 130.73 | 76.21 | -3.7316 | 0.0786 / 0.6638 |
| N10 | z1 | 145,152 | 184 | 188 s | 1.54878 | 126.69 | 72.31 | -3.7398 | 0.0790 / 0.6648 |
| N10 | f | 287,616 | 1,382 | 1,542 s | 1.54859 | 128.11 | 73.44 | -3.7378 | 0.0784 / 0.6662 |
| N4 | z1 | 145,152 | 303 | 254 s | 0.93870 | 64.58 | 21.63 | -1.4654 | 0.3343 / 0.6489 |
| H1 | z1 | 145,152 | 235 | 271 s | 0.50022 | 81.01 | 16.63 | -0.5043 | given, 0.010 |

- **N10 meets rules 1 to 6:** z1 is 1.13 counts from f in pressure drag (allowed 1.47), 1.42 in total drag (allowed 2.62, m's own distance), lift 0.01 %, lowest pressure 0.05 %, stations within 0.0014. It lies below f, m above it.
- N4: m had 65.81 and f 63.98 counts (first stage); z1 is 0.60 from f, m 1.83. Judge N4 and H1 with the rest.
- **No verdict before all thirteen flows are in.** Left: S6, L1, F4, T10, N16, N14, S10, C12, T15, T00. Go on with `bash run_z1.sh`; it skips what `results/done.txt` names with exit 0.

**Noted 2027-01-02 06:13, before the reading:** `L1_z1_f` (finest mesh, NLF(1)-0416 at 1.4 degrees, Re 1e6) reached its limit of 1,705 steps without meeting the solver's own test. Over the last 100 steps its lift moves by 4e-5 and its drag by 0.016 counts, but 300 steps before the end the drag still swung by 4 counts, because the transition stations moved. By the rule above, L1 therefore gives no verdict; it will be named and its numbers shown.

**Noted 2027-01-02 10:10, before the reading:** `N16_z1_f` (finest mesh, NACA 4412 near its largest lift) was stopped by the time limit of 1,800 s a run after 1,808 steps, without meeting the solver's own test. Over the last 181 steps its lift moves by 4.9e-5 and its drag by 0.05 counts, but by the rule written before the runs a finest mesh that does not settle gives no verdict. N16 is therefore named and not judged; its figures may be shown as information. A repeat with a longer limit would be a new run, decided openly when all flows are in, for L1 and N16 alike.

## S6g, a question raised by the finest run of S6 (written 2027-01-02 14:04, before the run)

S805 at 6 degrees: lift 0.8305 on m and 0.8305 on z1, 0.8838 on f, 0.8803 on the app's Standard mesh (page `s805_re1m`), about 0.874 in the tunnel (between 0.794 at 5.08 and 0.932 at 6.67 degrees). On m and z1 the lower side's transition stands at 0.900, the rearmost place the program allows; on f at 0.856 and on Standard at 0.869.
- **Run:** m with both stations held at f's, 0.3759 and 0.8558 (`S6g_z1`). Then the stations that its own pressure asks for are worked out with the solver's function.
- **Two answers on one mesh** if they lie within 0.01 chord of 0.3759 and 0.8558 (the program's own limit for a settled station): then the march went to the worse one. **One answer only** if the lower one lies at 0.9. Anything between: neither, and the search itself is looked at.
- Expected: two answers (0.7).

## Second stage for z1 READ, 2027-01-02 14:09: the option is NOT taken (`read_z1.jl`, `results/rules_z1.txt`)

All thirteen flows are in. The finest mesh did not settle on five (N14, N16, L1, F4, C12): no verdict there. On the other eight:
- **Met on four:** N4, N10, T00, H1.
- **Failed on four:** T10 (total drag 1.41 counts from the finest, 1.24 allowed), T15 (3.23, 2.18 allowed), S10 (lift 0.0047, 0.0024 allowed; lowest pressure of the lower side), S6 (drag and lift, but there Fine and z1 both went to another answer, see S6g).
- Rule 7 met: the same work as Fine (1.00 times). **Rule 8 failed:** mean distance of the drag 4.15 counts against Fine's 2.52; without the two flows whose finest run did not settle, 2.39 against 2.81, far from half.
- **By the rule written before the runs: Fine stays as it is, the option stays off.** Expected was 0.55 for rules 1 to 7 and 0.7 for rule 8: wrong.
- On T10 and T15 z1 lies below the finest mesh and Fine above it, by 1.4 and 3.2 against 1.2 and 1.2 counts. Since drag still falls from Fine to the finest, part of that may be the finest mesh's own error. This is a remark, not a way round the rule; it could only be settled by a new question written beforehand, on other flows.

**What it says of Fine, the mesh the app delivers,** against a mesh 1.5 times finer in both directions, flows whose finest run settled: turbulent sections 0.1 to 0.9 % too much drag, lift within 0.1 %; laminar sections 1.0 to 2.9 % too much drag, lift within 0.11 %. One flow of eight is another matter: S805 at 6 degrees, lift 6 % lower and drag 4.6 % lower, because transition on the lower side went to the rearmost place allowed (S6g). The guide has to say both.

### S6g read, 2027-01-02 14:20 (`results/S6g_z1.log`, `read_station.jl`)
- With the stations held at 0.3759 and 0.8558 Fine settles at **lift 0.8877** (drag 87.86 counts), near the finest mesh (0.8838, 86.85).
- **By the letter: one answer only.** The surface pressure of that flow asks for 0.3737 and 0.9000, as the accepted flow's does. Expected was two answers: wrong.
- **But the pressure is the wrong witness.** Read with the wall friction as well, the held flow asks for 0.3737 and 0.8631, within 0.01 of where it stands; the accepted flow (lift 0.8305) asks for 0.4313 and **0.8488**, 0.051 from its 0.9000: its lower layer has separated at 0.745 and the march did not look. The finest mesh had read the friction since its coarse start, Fine had not. So the accepted flow contradicts itself, and the other one does not.
- The reader gives the program's printed readings to four digits on the three runs that have them. Cure and its rules: `../transition_limit_20270102/PLAN.md`.
