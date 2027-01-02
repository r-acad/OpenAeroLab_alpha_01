# Maturity scores, low-speed half: C2, C5, C6, C8 (1 January 2027)

Independent auditor; built none of the work. Begun 22:53 on 1 January 2027, Madrid time. Read only: no flow run, no test series, no write in Git. The other parts of the suite are scored by another auditor.
Not opened, as asked: the two files `*_MATURITY_REPORT.md`.

**Places.** DOCS = `PRIV/memory/project_docs`; VAL = `PRIV/validation`; RV = `DOCS/_records/2027-01-01_reviews`; A30 = `DOCS/_records/2026-12-30_rescore/AUDIT_RESCORE_20261230.md`; A18 = `DOCS/_records/2026-12-18_rescore/AUDIT_RESCORE_20261218.md`; HLP = `DOCS/2026-12-28_HIGH_LIFT_PLAN.md`; `main:` = public main 8b8047f; spot = `low_speed/spot.out` beside this file.

**Scale**, applied as on 30 December. 1: informal evidence, gaps known. 2: documented and registered evidence on the main cases, and some independent review with a report on disk. 3: comprehensive, reviewed, uncertainty in numbers, automatic tests, repeatable. The level measures the evidence, not the agreement. A known fault that acts on delivered numbers and is not put in numbers or not cured counts against its element.

**§** = the level would be lower if only public main counted. I set it only where the level rests on code of an unmerged branch. Private records about main's own programs do not set it; the cells that lean on such records are named in section 5.

## 1. The matrix

Old → new; bold = changed.

| Row | G | P | CV | SV | V | U | GV | OR | SQ |
|---|---|---|---|---|---|---|---|---|---|
| C5 low-speed solver | 1 | 2 | 2 | **1 → 2** | 2 | 2 | **— → 2** | 2 | 2 |
| C2 low-speed and laminar design | 2 | 2 | 2 | 1 | 2 | **1 → 2** | 1 | **1 → 2** | 1 |
| C6 JXfoil and Airfoil Lab | 2 | 2 | 2 | 1 | 2 | **1 → 2** | 1 | **1 → 2§** (main: 1) | 2 |
| C8 controls, slats, slotted flaps | **1 → 2** | 1 | 1 | 1 | **1 → 2** | 1 | **0 → 1** | 1 | **1 → 2** |

Ten cells change, all upwards (C5 GV had no level before). None falls. None is a 3.
The main cause is the saved review reports of today (A, B, C, E, F and G for my rows): most of these cells had registered evidence already and lacked only the report.

## 2. Cells that change

### C5 SV 1 → 2
- **The condition set in advance** (A18:223): a similar family that can be rebuilt, read and reviewed.
- **Registered:** rules R1 to R3 and the procedure stand in VAL/mesh_family_20270101/PLAN.md:3, :19 and the lines after, before the runs.
- **Similar:** intervals within 3.4 % of the factor, the standard allows 5 % (PLAN.md:6; `results/mesh_nlf0416.txt`, `mesh_p3.txt`). Four levels, 56,212 to 645,120 cells. The middle one is the app's Fine mesh itself.
- **Main cases:** the laminar section NLF(1)-0416 and the hydrofoil at four conditions. All 30 runs are steady (spot 1). The fourth mesh came where the first three predicted on the hydrofoil (PLAN.md:107); limits 50 times tighter change no digit (:129).
- **Reviewed twice:** RV/REVIEW_F.md:84, :104-113 and RV/REVIEW_G.md:81.
- **Departures, stated by the author** (PLAN.md:7): 320 wall cells a side where the standard asks 400. Mine: nobody has recorded a rebuild compared by checksum; the generator and the outputs are stored.
- **Counts against it, and keeps it far from 3:**
  - R1 is missed for the drag of the laminar section: Fine is 3 to 4 % too high (spot 1).
  - Friction on the hydrofoil is 1.5 % (Fine) to 5.7 % (Standard) too low by the treatment of omega at the wall (VAL/wall_omega_20270101/PLAN.md:3). The cure is off after a missed rule (:83).
  - Both faults act on delivered numbers. Both are put in numbers, neither is cured, and the app's guide in main mentions neither.
  - Fine fails the app's own growth check on all six hydrofoil positions, 1.2022 to 1.2045 against 1.2 (REVIEW_F.md:18, :25). `main:designs/hydrofoil_C97/README.md:57` uses this mesh and does not say so.
- **Missing for 3:** the two cures, a mesh estimate beside each delivered number, more flows than six.

### C5 GV — → 2
- **Registered** rules J1 to J5 in VAL/cross_20261230/r4/R4.md:17 and the lines before; J1, J3, J4, J5 met (:28, :44, :52). J2 missed as written on 73,728 cells: 14 rows, traced to switches of the scheme (:39-40).
- **Independent:** reviewer G ran the sensitivity test and its own variants, 41 of 41 checks (REVIEW_G.md:87 and the table of the same section). Derivatives against flows settled anew: 2.5e-8 or closer (spot 7).
- **Automatic:** `main:tools/tests/pbcav_sensitivity.jl:57-85` covers angle, two transition stations, thickness, camber, nose, blunt base and the refusals; it is in the group `lowspeed` (`main:tools/tests/run_all.jl:21-22`), which passed on 8b8047f (spot 8).
- **Missing for 3:** predicted stations are held fixed; only the SST model; no derivative by control angle; J2. The review of the branch on 30 December ("seven findings", R4.md:53) left no report.

(What was said here on the laminar designs is left out: that work is not published yet.)

## 3. Cells considered and left

**C5**
- **G 1.** Nothing registered or reviewed on the wall nodes of the app's low-speed meshes. The family has its nodes set on the curve, but the check prints only how far they moved, and nothing for Fine itself (`mesh_nlf0416.txt`, "moved"). The standard asks 1e-10 chord on every level (VAL/mesh_review_20261212/STANDARD_V2.md:131) and lists subdivided low-speed meshes as failing (:753). No common definition is read by the solver. Cheapest cell of the row, see section 6.
- **CV 2.** REVIEW_I.md:190-208: the tests run the production code and could have failed; flat plate, made-up solutions, exact layer. Not 3: no made-up solution for the turbulence equations; the wall treatment of omega has a wrong limit on stretched cells (REVIEW_G.md:45, :84).
- **P, V, U, OR, SQ 2.** Strengthened by 31 cases that reviewer H checked, by the exact small-disturbance test (VAL/cross_20261230/r8/R8.md:3) and by automatic tests. Not 3: default largest lift 9 to 22 % too high near the stall (`low_speed/val_index_f646001.md:8`); drag 11 to 30 % short there (:9); no roughness model; no band on the page; no releases; the card tests do not run on GitHub (`run_all.jl:4`).

**C6**
- **P, V 2: no longer at risk.** A30:97 asked for a review of the new default equations. REVIEW_E is it: reproduced, and nearer to the tunnel in 19 of 21 cases on sections that had no part in the choice. Not 3: the largest lift is still +9 % on average; the drag correction fades with Mach number (:78).
- **SV 1, close.** For 2: a registered panel count (VAL/jxfoil_battery_20261211/REGISTRATION.md:176), its review, E's count on three sections (≤ 0.015 in largest lift), and the app's check with finer panels (`main:apps/airfoil_web/README.md:57-64`). Against: the battery's review found the flap's lift gain not converged at the default 160 panels (DOCS/_records/2026-12-11_maturity/REVIEW_W110_JXFOIL.md:387), and on steep-tailed hydrofoils the lift runs from 0.448 to 0.517 with the panels (VAL/ac75_angle_20261226/jxfoil/panels.txt:1-8). Known, acting on delivered numbers, not cured; the guide describes the check for the design page only. Missing for 2: a registered count on these two families with a rule for the panels.
- **GV 1, close.** Now automatic, and 4,000 random states agree (REVIEW_E.md:71). The same gap as on 18 December stays: the derivative by thickness with friction is 10 and 19 % from the difference, undecided (REVIEW_H.md:65; REVIEW_W110:190, :400).
- **G, CV, SQ 2.** Kept. CV: old equations equal XFOIL to 0.0001; the new ones have no second program.

**C8**
- **P 1.** Neither turbulence model qualified by the registered rule (HLP:137, read at :168). The flow leaves the flap too early, slats give too much lift, causes open. The laminar-front and SA runs of the three-gap section (S4-5, S4-6) have not run, and the SA series is unreviewed (REVIEW_B.md:143).
- **CV 1.** No made-up solution on the mixed mesh. REVIEW_H.md:38: today's mesh maker misses its own limits on the NACA 0012.
- **SV 1.** Two finer-mesh pairs, no family, none for the aileron sweeps (REVIEW_B.md:144).
- **U 1, close.** The guide gives a range for controls, reviewed. No mesh share; nothing for slats and flaps.
- **OR 1.** The user's own case now settles through the page (FR4, HLP:550). Against: GW6 missed; 5 of 77 angles of the aileron sweeps open, and 2 of 5 on the three-gap section (spot 3, 4); repeats started by hand.

## 4. Review H, when its findings are carried out

Judged as open at f646001. **None of them changes a level of mine**; several change the verdict of a case. Of the 12 control and flap cases none is "agrees" as a whole, so C8 V never leaned on them.

| Finding (REVIEW_H.md) | Effect on my cells once done |
|---|---|
| 1 `beside_panel_program` → partly (:19) | C5 V and C6 V: one "agrees" less; levels kept |
| 2 `gaw1_re2m`: wall correction 4.29 → 6.42 %, a miss (:26) | C5 V kept. C8 V: the same tunnel is used for the aileron, so the limits near 7 % become "not decided" |
| 3 `naca0012_ladson_panel`: rows past the stall, 16 % drag without strips (:33) | C6 V gains two largest lifts and becomes more honest; kept. Says that U lacks the free-transition drag at 4 to 9 million |
| 4 `naca0012_two_mesh_types` (:38) | **Holds C8 CV and SV down.** The thick-edge run on the normal mesh decides: if it gives +1.7 %, CV has a sound comparison again; if not, the slat and flap mesh loses lift and C8 V must be read anew |
| 5, 6 to partly (:47, :49) | C5 V, P: kept |
| 7 headline of ten sections (:51) | C6 V, U: wording only; E's own 21 cases do not leave sections out |
| 8 30P-30N drag 20 to 30 % high (:53) | C8 V kept (one more miss told). C8 P: one more open cause |
| 9, 10 Mach conversion and model names (:55, :57) | C5 CV: about 1 % in a comparison with other programs; kept |
| 11, 12, 27, 28 (panel pages) | C6 V: wording; kept |
| 13 cause told as fact (:63) | Supports C8 P at 1 |
| 14 claim on derivatives (:65) | Supports C6 GV at 1 |
| 15 to 26, 29 | No cell. 22 (raw runs of two cases gone, :76) limits what C8 and C5 V can ever reach for those cases |

The Validation folder will matter for SQ ("a reproducible case library") when merged and corrected; alone it gives no 3, because there are no releases.

## 5. §, and what rests on private records

- **§: C6 OR** only (`review-panel`, a86deb9; its tests passed on GitHub). Level on main alone: 1.
- `outer-rows`, `validation-cases` and `transition-elements` carry no level of mine: the two cures are off and failed a rule (outer-rows), the case library is under correction, and the 114 tests of `transition-elements` stand on the author's word and have not run on GitHub.
- Levels about main's own programs that lean on private records: C5 SV, C2 OR, C2 U, C6 U, C8 V, and the review reports themselves. An outsider with only the public repository cannot check them today.

## 6. The three cheapest steps that raise the most

1. **Panel method, no flow runs.** Merge `review-panel` after a short look at its cure by somebody else: C6 OR becomes 2 on main. Settle the derivative by thickness with friction in double precision, with a limit written first and the default equations: C6 GV 1 → 2. Two cells.
2. **Wall nodes on the curve, no flow runs.** Registered check with the standard's limit (1e-10 chord) of the app's low-speed meshes: Standard, Fine, blunt, hinge; a short review; the check in the automatic group. C5 G 1 → 2; the same table serves C8 G.

Next after these: a family on one aileron angle, the thick-edge run of finding 4 and the open S4 runs with a saved review (C8 SV, CV, P).

## 7. Spot checks (own script `low_speed/spot.jl`, output `low_speed/spot.out`)

| # | Quoted | From | Mine | Result |
|---|---|---|---|---|
| 1 | Fine 3.3 % too high in drag, limit 63.43 counts, order 2.21 | raw logs, 30 runs | 63.44, order 2.23; with the fourth mesh 63.3 to 63.9: 3.0 to 4.0 % | reproduced, as a range |
| 1b | hydrofoil condition 3: pressure drag 10.83, friction 62.42 | raw logs | 10.84, 62.41 | reproduced |
| 3 | aileron, largest lift with the correction −7.0 % neutral, −5.5 % at +20; default +13.7, +8.6 % | raw sweeps | −7.0, −5.8 (highest run, no parabola); +13.7, +8.4 | reproduced |
| 4 | flap at 40 degrees 2.495 and 3.711; slat E +10.2 %; 30P-30N 4.093 at 21 degrees | raw logs | 2.49546, 3.711; 3.954 = +10.2 %; 4.093 | reproduced |
| 5 | panel cure: 1,484 of 1,486 angles the same (HANDOVER.md:64) | stored polars | 1,502 of 1,504 the same; the same two angles differ | **count not reproduced, finding confirmed** |
| 6 | ten sections: 21.3 → 10.4 % mean size, mean +8.9 % | reviewer's raw files | 21.31, 10.44, +8.92 | reproduced |
| 7 | derivatives to 1e-7 or better against flows settled anew | reviewer G's file | 2.5e-8 at most; app mesh 1.4e-5 and 3.0e-5 | reproduced |
| 8 | all nine groups pass on 8b8047f | public interface of GitHub, 2 requests | nine of nine, 14:05 to 15:02 UTC, 1 January | reproduced |

Not checked by me: the growth figure 1.2045 (reviewer F built those meshes), the derivatives on meshes with a control, the water-tunnel drag study. I read the limits' dates through reviewers B and C, not through Git myself, except for the mesh family and the exact sensitivities, where I read the plan texts.

## 8. Files relied on (md5)


Finished 23:07, 1 January 2027, Madrid time. One Julia process at a time, two threads, no graphics card, two requests to GitHub. Only this file and the folder `low_speed/` were written.
