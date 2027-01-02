# The turbulence variable omega at the wall: why the friction is too low, and a cure (written 2027-01-01 17:21 Madrid, before any run on a section)

**The fault.** Review F pointed out that Fine's friction on the hydrofoil stays 0.9 counts (1.5 %) too low whatever the rows do; on Standard it is 3.5 counts (5.7 %). Next to a wall omega is v = 6 nu/(beta1 d^2). Across cells that grow by a fixed rate the difference quotients of 1/d^2 are wrong by the same share however fine the mesh is, so the error falls only linearly with the height of the first cell.

**The one-dimensional layer (`layer.jl`, 14 s), change of friction in per cent, growth 1.12:**
| first cell, wall units | 0.1 | 0.2 | 0.4 (Fine) | 0.8 | 1.4 | 2.0 | 2.8 (Standard) | 4.0 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| the solver now | -0.88 | -1.53 | -2.62 | -4.45 | -6.42 | -7.86 | -8.97 | -9.15 |
| three cells held at the exact value | -0.47 | -0.70 | -0.99 | -1.12 | 0.83 | 7.42 | 17.01 | 30.60 |
| the exact solution's own error taken out ("sub") | 0.19 | 0.22 | 0.31 | 0.47 | 0.74 | 1.10 | 1.55 | 1.74 |

**The cure**, PB_WALL_OMEGA=corrected (branch outer-rows, 0ed22e8, off): minus the error that the scheme makes on v is added to omega's equation in the cells of the column over each wall face. It depends on the mesh and the viscosity alone and costs nothing.

**NASA's flat plate, friction at x = 0.97 against the mean of three programs on 208,896 cells (0.002716), steady mode, read 17:15:** 816, 3,264, 13,056 cells: -6.24, -3.08, -1.56 % now; +1.16, +0.31, -0.02 % corrected. Steps 82, 178, 142 and 94, 193, 138.

## Sections: rules (before the runs; `run_wall.sh`, frozen copy wo1 = 0ed22e8, settings of the mesh study)
| rule | cases | what must hold |
|---|---|---|
| W1, same limit | H3, N4g, meshes c, m, f corrected | limit values of friction and pressure drag agree with those found without it (H3 62.42 and 10.83; N4g 42.94 and 21.09 on 645,120 cells, the best we have): friction within 0.5 counts, pressure drag within 0.3 (H3) and 0.7 (N4g) |
| W2, smaller error | the same and Standard (s) | friction's distance from the limit at most half of today's (H3: m 0.89, s 3.53; N4g: m 0.2, s 0.98) or under 0.3 counts |
| W3, nothing else worse | the same | lift and lowest pressure move from today's by no more than today's own error bar, or towards the limit |
| W4, cost | all | cells times steps at most 1.3 times today's, summed |
| W5, NASA | NACA 0012, sharp edge, Re 6e6, 0, 10, 15 degrees, s and m, with and without | m corrected inside the range of NASA's three programs widened by 2 % (0: 0.00792 to 0.00825, 10: 0.01211 to 0.01278, 15: 0.02143 to 0.02321); s corrected nearer to their mean than s today |
| W6, transition free | N4 (4 deg) and N16 (16 deg), s and m | settles; stations within 0.01 of today's on the same mesh |
If W1 fails the cure is wrong and stays off. If all hold it becomes the default on both meshes, on a branch of its own word of the user.
**Expected:** H3 friction m 62.5, s 63.0; N4g m 43.0, s 43.3. W1 0.85, W2 0.85, W3 0.8, W4 0.8, W5 0.6, W6 0.75.

**Precedent in our own records:** the cavitation path's check of 9 October 2026 (`memory/project_docs/2026-10-09_SMOOTH_WALL_OMEGA_CHECK_PREREGISTRATION.md`): same wall value, friction 5 to 6 % below CFL3D at a first cell of 1.6 wall units, drag -4.45 %; it was answered with finer cells. New here: why it is so (an error that does not shrink with the cells' size) and a cure without finer cells.
**The other solvers:** the hydrofoil solver has the same wall value (`cav_lin.jl`, 60 nu/(0.075 d1^2) on the face); the transonic solver holds the two cells next to the wall at 6 nu/(beta1 d^2).

**READ 2027-01-01 17:56, H3 with the corrected wall (counts):**
| mesh | friction, before | corrected | pressure drag, before | corrected | lift, before | corrected |
|---|---:|---:|---:|---:|---:|---:|
| s | 58.89 | 63.52 | 10.78 | 11.75 | 0.19305 | 0.18549 |
| c | 60.89 | 63.06 | 12.02 | 12.48 | 0.19029 | 0.18676 |
| m | 61.53 | 62.87 | 11.27 | 11.56 | 0.19016 | 0.18796 |
| f | 61.90 | 62.73 | 10.99 | 11.17 | 0.19003 | 0.18868 |
| limit | 62.42 | 62.33 (order 0.76) | 10.83 | 10.90 (order 2.17) | no order | 0.18976 (order 1.26) |
**W1 holds on H3:** the limits agree (friction 0.09, pressure drag 0.07 counts, lift 0.14 %): the same equations. **W2 misses on m by a hair** (0.452 against 0.445 counts), holds on s (1.10 against 1.77). **W3 FAILS:** the lift of m is 1.0 % low (before: 0.1 % high), of s 2.3 % low (before 1.6 % high); pressure drag 0.3 counts higher. Total drag of m +1.6 % against -0.6 % before. My expectation W3 (0.8) was wrong. The old wall error hid a second error of the other sign, which makes the layer too thick: friction and pressure drag too high, lift too low.
**The hydrofoil solver shows the same:** NASA's NACA 0012, drag at 0 degrees 0.008049 -> 0.008277 (NASA 0.00792 to 0.00825), at 10 degrees 0.012962 -> 0.013430 (0.01211 to 0.01278). Its December accuracy keys all together take away only 0.000022 of it (w12_10k), so neither the order of the turbulence's convection nor the boundary faces is the second error.
**Next, written before the runs:** m refined 1.5 times in one direction only with the corrected wall on H3 (run_dir.jl: t along the wall, n away from it, k along the wake). The direction that carries at least half of the lift's change from m to f (+0.00072) holds the second error. Expected: n (0.7).

**2027-01-01 18:05, how much of it is the wall layer itself** (layer_growth.jl; change of friction in %, first cell 0.1/0.4/1.4/2.8 wall units): with the cure and growth 1.03: 0.07/0.11/0.45/1.15; 1.06: 0.10/0.15/0.56/1.28; 1.09: 0.14/0.22/0.65/1.39; 1.12: 0.19/0.31/0.74/1.55; 1.18: 0.35/0.44/1.01/1.87. Fine's first cell is about 0.4: 0.31 % of the friction is the layer's, against 0.9 % found on H3. Two thirds of the friction's excess come from elsewhere.
**Transonic solver:** LUDWIG_SST_WALL_OMEGA=corrected built (two held cells, the cure above them). With it off cmesh_steady_newton (32 checks), cmesh_sst_separation (16) and transonic_design (24) pass; its own test cmesh_sst_wall_omega passes.

**2027-01-01 18:06, the same question to the hydrofoil solver, written before the runs** (run_nasa.sh): NASA's NACA 0012 at 0 and 10 degrees, 448 x 128 cells, made twice as fine in one direction only (t along the wall and the wake, n away from the wall with the first cell halved), with the corrected wall and with today's. Expected with the corrected wall: n takes at least half of the drag's distance to NASA's mean away (0.6). The corrected and today's wall must come closer together on n (sure, or the cure is wrong).

**READ 2027-01-01 18:36, Fine on H3 refined 1.5 times in one direction, corrected wall** (changes against m: 127,232 cells, lift 0.18796, friction 62.87, pressure drag 11.56 counts):
| refined | cells | lift | friction | pressure drag |
|---|---:|---:|---:|---:|
| away from the wall (n) | 191,744 | +0.00031 | -0.04 | -0.36 |
| along the wall (t) | 172,672 | +0.00023 | -0.10 | -0.04 |
| along the wake (k) | 145,408 | +0.00019 | 0.00 | +0.02 |
| all three (f) | 287,616 | +0.00072 | -0.14 | -0.38 |
The three add up to f. **No direction carries half of the lift's change: my expectation (n, 0.7) missed, and there is no single second error.** What the old wall treatment hid is the mesh's ordinary error, spread over the three directions; in the pressure drag it sits away from the wall, where the new rows act. In absolute terms it is small: 0.0018 of lift on m, as much as 0.016 degrees of incidence; W3's limit in per cent of a lift of 0.19 is a hard one. Total drag against the limit (73.23 counts): m +1.6 % with the cure, -0.6 % without; Standard +2.8 % with it, -4.9 % without.
**Consequence:** the cure is to be judged together with the rows (H3_both, N4g_both in run_wall.sh) and on the other sections, not alone.
**NASA's NACA 0012 in the hydrofoil solver, twice as many cells away from the wall, cure on:** drag 0.008277 -> 0.008272 at 0 degrees, 0.013430 -> 0.013427 at 10 degrees; lift 1.07642 -> 1.07657. Converged in this direction. My expectation (n takes half of the distance to NASA away) missed.

**2027-01-01 19:53, corrections after review G** (`memory/project_docs/_records/2027-01-01_reviews/REVIEW_G.md`: accept with changes, off, must not become the default now):
- Line 14: "-0.02 %" for the plate on 13,056 cells is a crossing of the reference, not the error. With the cure the plate's own limit is 2.7093e-3, and the three meshes are 1.4, 0.6 and 0.2 % above it. The old wall's own limit is 2.7117e-3.
- Line 28: "New here" is wrong. The correction of omega at the wall by the exact wall solution is published: Tomboulides et al. 2018 and Lloyd et al. 2020 (the k-tau form is preferred there); the reviewer opened both.
- `results/hydrofoil_0.csv` and `hydrofoil_1.csv` come from runs that had not settled: not to be used.
- The wider tests the review asked for are in the public tests since 08aad75 (branch outer-rows).

**READ, NASA's NACA 0012 in the hydrofoil solver, twice as fine in one direction** (drag at 0 / 10 degrees, lift at 10):
| wall | base | away from the wall (n) | along the wall (t) |
|---|---|---|---|
| corrected | 0.008277 / 0.013430 | 0.008272 / 0.013427, 1.07657 | 0.008232 / 0.013242, 1.07734 |
| today's | 0.008049 / 0.012962 | 0.008132 / 0.013138, 1.07948 | 0.008004 / 0.012774, 1.08200 |
With the cure the rows away from the wall are converged; without it they still move by 1.0 and 1.4 %, towards the cured value. Finer cells along the wall take 0.5 and 1.4 % off in both. NASA: 0.00792 to 0.00825 and 0.01211 to 0.01278.

**READ, N4g with the corrected wall** (counts):
| mesh | lift | pressure drag | friction | total |
|---|---:|---:|---:|---:|
| s | 0.93639 | 22.32 | 43.51 | 65.84 |
| c | 0.93656 | 27.16 | 43.14 | 70.29 |
| m | 0.93800 | 23.26 | 43.13 | 66.39 |
| f | did not settle in 335 steps and 2525 s: lift 0.951 and still moving | | | |
W2 misses on s (0.57 against 0.49 counts). The finest mesh has no steady answer yet, so W1 cannot be read on this section.

**Where friction rises behind a fixed station** (onset.jl): station at 0.010 chord: 0.0011 to 0.0053 chord behind it, moving with the cells along the wall, worth 0.2 counts on Fine. Stations at 0.336 and 0.648 (N4g): 0.010 and 0.022 to 0.027 behind, the same on all meshes, so it belongs to the model. Documented, no cure now.

**Decision (lead): the corrected wall stays OFF.** W3 stays failed as written. A new trial needs new rules first: drag and lowest pressure at the required lift.

**READ 2027-01-01 21:20, NACA 0012, sharp edge, 10 degrees, Re 6e6, turbulent (T10_now, T10_corr; low-speed solver):**
| wall | mesh | lift | drag | of it friction | steps |
|---|---|---:|---:|---:|---:|
| today's | Standard | 1.07444 | 0.011923 | 0.006014 | 245 |
| today's | Fine | 1.06651 | 0.012475 | 0.006226 | 246 |
| corrected | Standard | 1.06600 | 0.012820 | 0.006355 | 365 |
| corrected | Fine | 1.06401 | 0.012739 | 0.006316 | 267 |

NASA's three programs: 0.01211 to 0.01278. Standard to Fine changes the drag by 4.6 % today and by -0.6 % with the cure, the lift by -0.7 % and -0.2 %. So on this section the cure makes the coarse mesh nearly as good as the fine one; on Standard it lies 0.3 % above NASA's range, on Fine inside. Costs half as many steps again on Standard. This speaks for a new trial with rules at the required lift (see the decision above, which stands).

**READ 2027-01-01 21:24, N4g with the corrected wall and the new outer rows z1 (N4g_both, 145,152 cells):** lift 0.93840, pressure drag 21.61, friction 43.10, total 64.71 counts, 336 steps, 236 s. Fine with the corrected wall alone: 23.26, 43.13, 66.39. So the rows take 1.7 counts of pressure drag off here as well and leave the friction alone: the two changes act independently on this section. H3_both is next.

**READ 2027-01-01 22:00, H3_both, T00 and T15 with the corrected wall:**
| case | mesh | lift | pressure drag | friction | total, counts | steps |
|---|---|---:|---:|---:|---:|---:|
| H3, corrected, rows z1 | 145,152 | 0.18799 | 11.33 | 62.85 | 74.18 | 153 |
| NACA 0012, 0 deg, today's wall | Standard | 0 | 13.14 | 64.86 | 78.00 | 302 |
| the same | Fine | 0 | 13.81 | 67.41 | 81.22 | 212 |
| corrected | Standard | 0 | 14.10 | 68.84 | 82.94 | 177 |
| corrected | Fine | 0 | 14.06 | 68.45 | 82.51 | 166 |
| NACA 0012, 15 deg, corrected | Standard | 1.47852 | 176.35 | 55.12 | 231.47 | 302 |
| the same | Fine | 1.48177 | 171.82 | 54.98 | 226.80 | 693 |

0 degrees: Standard to Fine changes the drag by 4.1 % today and by 0.5 % with the cure. Fine with the cure is 82.51 counts; NASA's range is 79.2 to 82.5, so at its upper end. T15 with today's wall is running.

**READ 2027-01-01 22:03, T15 with today's wall, beside the corrected one above:**
    CASE T15_now level s cells 73728 STEADY      323 steps    151 s  CL 1.50525591 CD 0.020914880 CDp 0.015628735 CDf 0.005286144 CM 0.01818395  cpmin_up 
    CASE T15_now level m cells 127232 STEADY      496 steps    242 s  CL 1.49103686 CD 0.021901573 CDp 0.016457375 CDf 0.005444198 CM 0.01959994  cpmin_up

**READ 2027-01-01 22:12, N4 (NLF(1)-0416, 4 degrees, predicted transition), s and m, rule W6:** settled on both meshes (127 and 400 steps; today's wall 125 and 271). Transition upper/lower: 0.3337/0.6460 (s) and 0.3362/0.6490 (m), today 0.3333/0.6460 and 0.3360/0.6484: within 0.001, so W6 is met at 4 degrees; 16 degrees (N16) is running. Total drag 65.93 (s) and 66.39 (m) counts, today 63.69 and 65.81: Standard to Fine 0.7 % instead of 3.3 %. Lift 0.93630 and 0.93801, today 0.93970 and 0.93888.

**READ 2027-01-01 23:19, N16 (NLF(1)-0416, 16 degrees, predicted transition), rule W6:**
| wall | mesh | lift | drag | transition upper/lower | steps |
|---|---|---:|---:|---|---:|
| today | Standard | 1.92089 | 0.031459 | 0.00586/0.6815 | 232 |
| today | Fine | 1.89277 | 0.034050 | 0.00607/0.6848 | 1607 |
| corrected | Standard | 1.87201 | 0.035364 | 0.00662/0.6820 | 526 |
| corrected | Fine | 1.88313 | 0.034842 | 0.00684/0.6847 | 2313 |

All four settled, stations within 0.001 on the same mesh: **W6 is met at both angles.** Standard to Fine changes the drag by 8.2 % today and by -1.5 % with the cure, the lift by -1.5 % and +0.6 %. Cost in steps: 2.3 times on Standard, 1.4 times on Fine, so W4 would not hold on this flow alone. The list of wall runs is finished. The decision above stands: W3 failed as written, the cure stays off until a new trial with rules written first (drag and lowest pressure at the required lift).
