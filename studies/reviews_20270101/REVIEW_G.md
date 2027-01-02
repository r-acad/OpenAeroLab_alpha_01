# Review G: the rebuilt mesh option and the new treatment of omega at the wall (branch outer-rows, 0ed22e8 and 2e7ffa2)

Written 2027-01-01 19:00 (machine clock, Madrid zone). Own scripts and their printed output: folder `G/`. Processor only. Nothing under review was changed; I worked on fixed copies of 2e7ffa2 (new) and 8b8047f (before).
Words: **option** = `PB_WALL_OMEGA=corrected` (low-speed solver) and `wallw=1` (hydrofoil solver). **H3** = hydrofoil C97, condition 3. **N4g** = NLF(1)-0416, 4 degrees, transition held. **Fine / Standard** = the app's meshes (m / s in the study). **Wall unit** = the usual y+; "first cell" is its height. One **count** = 0.0001 of drag coefficient. **PLAN** = `validation/wall_omega_20270101/PLAN.md`. "Rows" = the mesh option `PB_MESH_REMAP_ZONES`.

## Verdicts
- **Mesh option: ACCEPT**, switched off. All findings of review F about it are answered. The default has to wait for the runs with it (N4g_rows, H3_rows), which had no results when I wrote.
- **Wall treatment: ACCEPT WITH CHANGES**, as an option that is switched off. The derivation is right and both solvers do what is described. **It must not become the default now** (findings 1 to 3).

## Findings on the wall treatment, by weight

**1. Alone, it improves the friction but makes lift and pressure drag worse in all four cases, and the total drag in three of them.** (PLAN 21, 31-39, 55-56; `results/H3_corr.log`, `N4g_corr.log`.) *Blocks the default.*

| distance from the limit | H3 Fine, today | option | H3 Standard, today | option | N4g Fine, today | option | N4g Standard, today | option |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| friction, counts | -0.9 | +0.5 | -3.5 | +1.1 | -0.2 | +0.2 | -1.0 | +0.6 |
| pressure drag, counts | +0.4 | +0.7 | -0.1 | +0.9 | +2.0 | +2.2 | +0.5 | +1.2 |
| lift, % | +0.2 | -1.0 | +1.7 | -2.3 | -0.1 | -0.2 | 0.0 | -0.3 |
| total drag, % | -0.6 | +1.6 | -4.9 | +2.7 | +3 | +4 | 0 | +3 |

(H3 limits: friction 62.4, pressure drag 10.87, lift 0.1898. N4g: the run on 645,120 cells for the parts and the lift, about 63.7 counts for the total.)
- The author has already read W3 as failed on H3. N4g, which came in since, points the same way: the lift moves away from the limit on both meshes, and W2 misses on Standard (0.57 counts, allowed 0.49).
- The cause is not the option. It removes one error and uncovers others of the opposite sign. This is still a worse result for a user of the app.
- **The rows will not repair H3.** On H3 they change the pressure drag by -0.28 counts and the lift by only +0.00001 (b7w against m). My forecast for H3_both: lift 0.1880 (still 1.0 % low), pressure drag 11.3, total 74.1 (still about 1 % high). For N4g_both I expect 64.5 counts, better than today's 65.8.
- PLAN 55 now calls W3's limit "a hard one". It was set before the data; do not loosen it afterwards. A fair new question, registered before its runs, is drag and lowest pressure **at the required lift**, which is how C97 is used.

**2. The "second error" in the friction has a place: the point where turbulence sets in.** (PLAN 39, 55: "makes the layer too thick", "no single second error".) *The explanation is incomplete.*
Turbulence is switched on at 0.010 chord, but the friction rises later, and the place moves with the cells along the wall (`parts.out`, `parts_dir.out`, upper side, half-way point of the rise):

| mesh | c | m | m, rows refined | m, wake refined | m, refined along the wall | f | 645,120 cells |
|---|---:|---:|---:|---:|---:|---:|---:|
| x | 0.0113 | 0.0119 | 0.0119 | 0.0119 | 0.0141 | 0.0141 | 0.0153 |

- It is the same with the old and the new wall, so the option does not cause it.
- The stretch from 0.009 to 0.020 chord alone holds 0.21 counts of Fine's excess of about 0.5. Refining along the wall takes 0.121 counts out of it; the whole friction falls by 0.101. So this shift explains all of that direction's effect.
- For friction there is thus one clear second error. For pressure drag it is the rows (93 % of the change from m to f). Only the lift is spread out (43, 32 and 26 %).
- **The hydrofoil solver points the same way** (NASA's NACA 0012 with the option; runs `nasa*_n1`, `nasa*_t1`, read at 19:00). Rows twice as fine change the drag by nothing (0.008277 to 0.008272 at 0 degrees, 0.013430 to 0.013427 at 10). Cells along the wall twice as fine lower it to 0.008232 and 0.013242, by 0.5 and 1.4 %. That flow is turbulent from the nose, so there it is not the station; I did not look for the place.
- *Suggest:* smaller cells along the wall at the station, or a turbulence source that rises over a stated length. Test it on H3.

**3. The rules W2, W3 and W5 judge the sum of all errors, not the option.** (PLAN 17-26.) *Change before the next readings.*
- W1 (same limit) is the real test of correctness. A correct build can meet it, and it holds on H3. W4 (cost) and W6 (settles, stations) are fair.
- W2, W3 and W5 can fail for a correct build, because another error was being hidden. That has now happened with W3.
- W3 is unclear: "or towards the limit" does not say what counts if a value passes the limit and ends farther off. It leaves out total drag.
- W5 will probably miss on Fine. In the hydrofoil solver with the option the drag at 0 degrees is 0.008277, outside the window (0.00792 to 0.00825), and inside only with cells along the wall twice as fine (0.008232). At 10 degrees it stays outside on all three meshes (0.01343, 0.01343, 0.01324; window to 0.01278). My forecast for the low-speed solver on Fine: 0.0083 and 0.0128.
- **NASA's reference programs have the same kind of fault.** On the plate's 816 / 3,264 / 13,056 cells they lie below their own limits by 5.3 / 2.6 / 1.2 % (FUN3D), 2.8 / 1.7 / 0.8 % (SC/Tetra) and 7.9 / 3.7 / 1.6 % (GHOST) (`limits.out`). A window around values from finite meshes therefore leans towards the old wall. Use limits, or say so.
- *Missing:* a comparison on the same mesh with an independent way of solving the same equations (finding 5); largest lift; low Reynolds number with a bubble; a deflected control; C97's margins at the required lift; the stall correction and the predicted transition with the option; card against processor with the option; a second laminar section; wall units stated for each case.

**4. "0.02 % low on 13,056 cells" is a crossing, not an accuracy.** (PLAN 14.) *Misleading.*
The three values fall through NASA's mean. Their own limit is 2.7093 (x 0.001; order 1.33), 0.25 % below 2.716. Measured from that limit the errors are +1.4, +0.6 and +0.2 %. The old wall's limit is 2.7117, so the two agree within 0.09 %. That is the strong statement; use it.

**5. "New here" is not right: cause and cure are published.** (PLAN 28.) *Correct before anything is published.* I opened these sources:
- **Tomboulides et al. 2018**, Int. J. Heat Fluid Flow (manuscript, OSTI 1472080): omega is split into 6 nu/(beta y^2) and a remainder, and only the remainder is solved for, also for SST. Same idea as here.
- **Lloyd et al. 2020**, Int. J. CFD 34(3) 204-225, doi 10.1080/10618562.2020.1732941 (accepted manuscript): trace about 10 % of friction at a wall unit near 1 to "the singular behaviour of omega"; equivalent forms give below 1 % there. They prefer **k-tau** (tau = 1/omega), which is bounded at the wall and needs no wall distance. This is probably the better long-term route.
- **US patent 11544431** (Dassault Systemes): a wall value plus a rescaled face slope for the same finite-volume error. A different means to the same end.
- **Eca and Hoekstra 2004**, J. Fluids Eng. 126(6) 900-910: I read the abstract only. It compares three ways to set omega at the wall of a plate.
- What may still be new is the form: a source fixed by the mesh, added to an unchanged equation. I did not search for that exhaustively.

**6. The layer's percentages overstate the effect, and above about 5 wall units the option does nothing useful.** (`knobs.jl` 269-272, `assemble_komega.jl` 157-158, `cav_lin.jl` 621-622.) *Wording.*
- On a real plate (first centre 0.19 wall units) the friction changes by 2.0 %; the one-dimensional layer says 2.9 %.
- First centre at 7 / 15 / 22 / 34 / 49 wall units: 2.61 / 3.28 / 2.55 / 1.49 / 0.78 with the option, 2.64 / 3.33 / 2.55 / 1.49 / 0.78 without; the limit is 2.71. Both are equally wrong. All runs settle. Put the range into the knob's text.

**7. The project's tests are too narrow.** (`pbcav_wall_omega.jl`, `hydrofoil_solver.jl` 62-73.) *Small; I covered the gaps and found no fault.*
The low-speed test sets omega's gradients to zero, which hides the part for slanted cells, and uses a right-angled plate. The hydrofoil test looks at one column and at constant viscosity. No test covers the exact sensitivities or the card with the option. My scripts `imbalance.jl`, `hydro_jac.jl` and `sens_wall2.jl` can be taken over.

**8. Two files must not be used.** `results/hydrofoil_0.csv` and `hydrofoil_1.csv` come from unsettled runs (remaining imbalance 1.8 and 439). Delete or mark them.

## Findings on the mesh option (all small)
**9.** The heights asked for are not quite reached. For `0.1,0.6;4,1` the ratio is 0.78 at 0.1 chord, 0.64 at 0.3, 0.63 at 1, 0.73 at 3 and 0.98 at 15. "The rows at the wall stay" holds to the last bit for about 10 rows on Fine and 3 on Standard. Say so in the knob's text.
**10.** Some permitted values build meshes that fail a check (`0.1,2.0;4,1`, `1e-3,0.5`). The app then refuses them, which is right.
**11.** The public C97 page (`designs/hydrofoil_C97/README.md` 57) still does not say that its Fine mesh fails the app's growth check on all six conditions (1.2020 to 1.2043, limit 1.2).

## Claims recomputed
| claim | author | mine | |
|---|---|---|---|
| wall layer, growth 1.12, first cell 0.4 / 1.4 / 2.8 wall units, today, % | -2.62 / -6.42 / -8.97 | -2.78 / -6.65 / -9.35 | reproduced |
| the same with the option, % | 0.31 / 0.74 / 1.55 | 0.15 / 0.50 / 1.24 | reproduced; I average the eddy viscosity by distance, as the low-speed solver does |
| H3 limits with and without the option: friction; pressure drag | 62.33, 62.42; 10.90, 10.83 | 62.33, 62.41 to 62.46; 10.90, 10.84 to 10.85 | reproduced (`limits.out`) |
| shares of the three directions on H3 | tables in PLAN 49-54 | the same; they add up to 99 to 102 % | reproduced (`directions.out`) |
| hydrofoil solver, old and new wall come together on finer rows | expected | 0.000228 apart on the first mesh, 0.000140 on rows twice as fine (0 degrees) | confirmed |
| meshes `0.1,0.6;4,1` and `0.1,0.5;3,1` pass the checks on C97 | yes | yes, growth 1.152 to 1.155 and 1.145 | reproduced (`zones.out`) |
| N4g: Fine has 2.1 counts too much drag | 2.1 | 2.1, range about 1.9 to 2.5 | reproduced |

## Your five questions
1. **Derivation:** right. My own algebra gives 6 nu/beta1, and my own layer program (`column.jl`) the same pattern: imbalance over destruction -0.29, +1.78, +0.36, +0.17 in cells 1 to 4 at growth 1.12, whatever the first cell's height. In a proper family (growth to its square root, first cell halved) the friction error falls with order 1.1 without and about 2 with the option, to the same limit, so it is consistent.
   Where the assumption fails: corners, a hinge with the control at 30 degrees and a blunt edge leave 2 to 9 wall faces with more than 10 % over. That is few, but I ran no flow with a control or a blunt edge, so its effect is not shown. Cutting off at 1,000 first heights makes no difference.
2. **Implementation:** as described in both solvers. Put into the solver's own full equations, slanted cells included, 6 nu/(beta1 d^2) leaves at most 0.1 % in rows 1 to 8 (six meshes, low speed) and 0.2 % in rows 1 to 6 (hydrofoil). Signs, wall face, outward path and the part on the diagonal are right. In vapour the term uses each cell's own density and viscosity; the matrix stays exact there (3e-16). **Default unchanged to the last bit:** a settled plate, hydrofoil residuals (C and C+H meshes, SST and SA, with vapour viscosity), meshes and receipts.
   **Exact sensitivities:** I suspected the switch in `_k_kw_wallfix!` (`assemble_komega.jl` 192), which lies just where omega equals 6 nu/(beta1 d^2). Not confirmed: with 25 cells within 0.1 % of the switch, derivatives by angle and camber agree with flows settled anew to 2.4e-8 and 2.6e-11 (41 of 41 checks).
3. **Rules:** finding 3. 4. **Mesh option:** answered; `0.1,0.6;4,1` and `0.1,0.5;3,1` pass every check on C97 (six positions), NLF(1)-0416, NACA 0012, 0009 and 65-415, and with controls at 20 and 30 degrees. The corrections in `mesh_family_20270101/PLAN.md` are right; I reproduce 63.7 counts and "about 2.1 counts, 3.3 % too much" (range about 1.9 to 2.5). 5. **Published work:** finding 5.

The project's own tests on the fixed copy: `pbcav_mesh_zones` 29 of 29, `pbcav_wall_omega` 8 of 8, `hydrofoil_solver` 22 of 22.

## What I suggest
Merge both options switched off, after findings 4, 5, 6 and 8. Then cure the onset (finding 2), run rows and wall together, and decide by rules written anew on the total and at the required lift.

## Not checked
- I computed no airfoil flow myself on Fine or Standard; those figures are read from the author's logs. My own flows are plates and small test meshes.
- The graphics card, in particular card against processor with the option. Cavitating flows with the option (only its equations, not a settled flow).
- The transonic solver's version (afae213) and the faster carry-over tool (3d7717d): later commits, outside this task.
- Sections of several elements, a Gurney flap, roughness, W5 and W6 in the low-speed solver, H3_rows, N4g_rows, H3_both, N4g_both and N4g_corr's mesh f: no results yet.
- Time per run: I took the author's figures; the machine was shared.
