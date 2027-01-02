# How many panels does the panel method need? (plan item PAN-3)

Written 2027-01-02 05:48 Madrid time, before any run of this study.

**Question.** JXfoil places 160 panels, as XFOIL does. Is that enough, and if not, which number and spacing?

**Known before** (`../ac75_angle_20261226/jxfoil/panels.txt`, 26 December): NACA 2412 moves by 0.0004 in lift between 160 and 320 panels. A hydrofoil section whose upper side closes at 21.6 degrees moves from 0.448 to 0.517. Plotted against the length of the last panel, its lift rises by about 0.030 each time that length shrinks by a factor of 2.7, from 0.0078 down to 0.0008 chord, without slowing down. So I expect **no limit** on such sections: more panels would not cure it.

## Runs

Panels 120, 160, 240, 320, 480; share of the trailing edge (`cterat`) 0.15 (XFOIL's), 0.6, 1.2. Each case with free transition (N = 9) and with strips at 0.05 on both sides. Default equations, Mach 0, every angle solved alone.

| Section | Reynolds number | Angles (deg) |
|---|---:|---|
| NACA 0012 | 3 million | 0, 4, 8 |
| NACA 4415 | 3 million | 0, 4, 8 |
| Eppler E387 (laminar bubble) | 200,000 | 2, 6 |
| NACA 2412, hinge at 0.75, flap 0, +10, -10 | 3 million | 0, 4 |
| NACA 0012, hinge at 0.70, flap +20 | 3 million | 0, 4 |
| Hydrofoil C97, condition 1 | 8.18 million | 0, 1 to the nose-to-tail line |
| NACA 66 (modified), 9 % | 1.5 million | 1, 3 |

20 cases, each with both kinds of transition, 15 panel settings: 600 solves. Package: main 8b8047f with the change of PAN-2, which does not touch plain solves.

## Rules

- **N1, is there a limit?** A case has one if the three spacings at 480 panels agree within 0.5 % in lift (or 0.002) and 1 % in drag. Its reference is then the mean of the three. A case without a limit is listed and takes no part in N2.
- **N2, choice.** The cheapest setting for which every case with a limit lies within **1 %** of the reference in lift (or 0.003), 1 % in drag and 0.02 in lowest pressure coefficient, and the gain in lift by each flap within 1 %.
- **N3, default.** The setting of N2 becomes the default if it takes at most twice the time of 160 panels; above that it becomes an option. XFOIL's equations keep 160 panels at 0.15, because they serve the comparison with XFOIL. If 160 at 0.15 passes N2, nothing changes.
- **N4, sections without a limit.** More panels are no cure. A number that can be read from the section or the solution (closing angle, shape factor at the edge) has to tell them from the others, and the result then says that the lift depends on the panels. It is chosen on these sections and checked on at least four others.
- A solve that does not settle is counted as a miss of its setting; if it fails at every setting, the case is left out and named.
- No limit is changed after the first result has been read.

**Expected:** N1 fails for C97 and holds for the rest, perhaps not for the flap at 20 degrees. N2 gives 240 panels, mainly because of the flaps and of the bubble.

**When a default changes,** the stored panel values move. The plan (section 15) wants published numbers moved once, so the new default goes into `main` together with the other decisions of that kind.

## Side trial for N4, 09:23, written before its run

Met by chance while the example of the public design loop was made: NACA 0015, Re 3 million, 4.05 degrees, free: lift 0.452 with the usual open edge (gap 0.00315 chord) and **0.400 with the edge closed**, 160 panels; without friction both give 0.500. So the weakness of the hydrofoils can be switched on by the edge alone, on a plain section.

`edge.jl`: NACA 0015 and 0012, closed and opened by 0.0001 to 0.00315 chord (the thickness is opened in proportion to x), 4 degrees, strips at 0.05 and free; 160 panels with edge share 0.15 and 1.2, 320 with 1.2; also C97, condition 1, opened in the same way. Exploration, no rule: it is to show (a) whether the closed edge has no limit with the panels while the open one has, (b) from which gap on the answer is steady, (c) whether the answers of small gaps tend to the closed one or to the open one. It takes no part in N1 to N3.

### Reading of `edge.jl`, and a cause, 09:37

| Lift with friction, 160 panels / 160 with fine edge / 320 | closed edge | gap 0.0001 | usual gap |
|---|---|---|---|
| NACA 0015, 4 degrees, strips | 0.417 / 0.426 / 0.430 | 0.438 / 0.440 / 0.440 | 0.452 / 0.452 / 0.452 |
| NACA 0015, free | 0.394 / 0.404 / 0.421 | 0.423 / 0.426 / 0.426 | 0.452 (main run) |
| NACA 0012, free | 0.402 / 0.407 / 0.411 | 0.421 / 0.423 / 0.425 | 0.444 / 0.444 / 0.444 |
| C97 condition 1, strips | **0.342 / 0.387 / 0.404** | 0.432 / 0.430 / 0.430 | 0.479 / 0.477 / 0.479 (a gap it does not have) |

(a) The open edge has a limit, the closed one climbs with the panels towards the limit of small gaps. (b) From a gap of 0.0001 chord on the answer is steady within 0.6 %. (c) The closed-edge answer is the unfinished one: its lift is 2 to 20 % too low.

**Cause, found by reading the code.** With a closed edge the last row of the panel system is "no velocity inside the corner of the edge", taken at a point on the bisector (`GGCALC` of XFOIL). The sources on the body act on that point and are counted there. The sources of the **wake** act on it too, and they begin right at the edge; but `QDCALC` sets their part to zero. Its comment gives the reason: "sharp TE gamma extrapolation also has no source influence". That was true for an older form of the row, an extrapolation of the vortex strength; the row was changed, this line was not. It stands so in the original XFOIL (`xpanel.f`, line 1847) and JXfoil took it over faithfully. Without friction there are no wake sources, so both edges agree there.

**Cure to be tried:** the wake sources' part at the same point, with the same sign as for the body's sources. **Rules, written before the trial:**
- **W1** With strips at 0.05 the closed edge's lift for the three panel settings lies within 1 % of its mean, for all three sections.
- **W2** With strips it lies within 2 % of the lift at gap 0.0001, for all three sections and settings.
- **W3** With an open edge, and without friction, every number is the same bit for bit.
- **W4** `equations = :xfoil`, which is there to repeat XFOIL, keeps XFOIL's row.
- Expected: W1 to W3 met. If the closed edge still climbs with the panels, the cause is not (only) this line.

### Trial of the cure, read 09:48 (`edge_wake_row.jl`, `read_edge.jl`, `results/edge_rules.txt`)

| Closed edge, lift at 160 / 160 fine edge / 320 panels | as in XFOIL, from the lift at gap 0.0001 | wake sources counted |
|---|---|---|
| NACA 0015, strips | -4.7, -3.0, -2.1 % | +0.4, -0.0, -0.1 % |
| NACA 0015, free | -6.8, -5.1, -1.1 % | +0.8, 0.0, -0.1 % |
| NACA 0012, strips | -2.5, -1.7, -1.3 % | +0.3, 0.0, -0.1 % |
| NACA 0012, free | -4.7, -3.9, -3.2 % | +0.8, +0.2, -0.3 % |
| C97 condition 1, strips | **-20.8, -9.9, -6.2 %** | -2.0, -1.1, -0.6 % |

- **W1 met** (largest deviation from the mean 0.6 %). **W3 met** for open edges (10 of 10 lines the same).
- **W2 missed in one of its nine figures, by a hair:** C97 at the coarsest setting, 2.02 % against a limit of 2 %. The rule stays as written. The rest falls with the panels, so this is ordinary coarseness on a very thin, hollow tail.
- **The original XFOIL has the same fault.** Its own program, same outlines, edge closed against open by 0.0002: NACA 0015 strips 0.4218 / 0.4419, free 0.3992 / 0.4277; NACA 0012 0.4340 / 0.4453 and 0.4041 / 0.4246; C97 (every seventh point) 0.3566 / 0.4479 and 0.4136 / 0.4926.
- **C97 condition 1 with free transition** (read when it ended, `results/edge_rules.txt`): as in XFOIL -17.8, -12.5, -13.0 %; wake sources counted -1.6, -0.9, -1.1 %. W1 and W2 met, and the point at 320 panels that did not settle before settles now. W3: 12 of 12 lines the same.
- This explains most of what this folder set out to count for closed sections (N4). The count itself goes on with XFOIL's row, as registered; the two hydrofoils are counted again with the cure afterwards.
- ~~XFOIL's manual advises to open a closed edge by 0.0005 chord and calls its own treatment of it ad hoc; it does not name the cause.~~ **Wrong source, corrected 2 January after review Q:** the manual of this version of the program (6.9) says neither. The advice may stand in the primer of version 6.5 (1995), which nobody here has read. A search of the web found no source that names the cause.

**Branch `closed-edge`** (from `main`, worktree `T/ce1`): setting `edge_wake` of `BLModelParams`, on with RFOIL's equations (the default), off with `equations = :xfoil` (W4). It changes results of every closed section in the app and in the design tools, so it goes into `main` only after a review and on the user's word.

### Hydrofoil C97 at its six conditions again (registered 10:09, before the run; `c97_six.jl`)

- **Question:** on the page `hydrofoil_three_solvers` the panel method needs a larger angle than the low-speed solver at every condition (0.90 degrees at the first, 0.11 to 0.36 at the others looked at) and gives a lower lowest pressure (-0.78 against -0.58 at the first). "The cause has not been found." All six outlines have a closed edge. Is it this fault?
- **Run:** the six outlines of the page, strips at 0.01 chord, required lift; 160 and 320 panels; XFOIL's equations, RFOIL's with `edge_wake` off, and on.
- **Reading, X1:** the fault counts as the cause at condition 1 if the lowest pressure with `edge_wake` lies within 0.04 of the low-speed solver's -0.579 (0.04 is the distance between the two flow solvers there) for both panel numbers, while it does not with the setting off. Between 0.04 and 0.10: part of the cause. Otherwise: not the cause.
- **X2:** at the other five conditions the mean distance from the low-speed solver's lowest pressure is smaller with the setting than without.
- Angles are printed from the outline's own chord, which turns with the flap; the page's tables count from the section with its flap at zero. Angles are therefore compared between the three forms of the panel method, not with the table, until the offset is settled.

**10:15. Committed as 6716e5a on `closed-edge`.** Whole panel suite: 26 sets, 1,033 checks, all pass.
- The app's panel page calls `solve_coupled_case` with the default settings; that goes to the cured solver, so the app's answers for closed sections change with this branch.
- **Not changed:** the older iteration in the same file (`_surface_wake_source_influence`, called by `_coupled_global_newton_step` and `_mrchue_surface_step`). `solve_coupled_case` falls back to it when the main solver does not converge. It keeps XFOIL's row. To be said in the README together with the reviewer's changes.
- The first README text said that drag changes by less than 1 % and lift of the NACA sections by 2 to 6 %. The tables say: lift 1 to 8 %; drag below 1 % with fixed transition, up to 20 % with free transition on C97. Corrected before the commit.

**10:29, 2 January. X1 and X2 read (`results/c97_six.txt`, `c97_six.jl`): both met.**

| Condition 1, lift 0.50: lowest pressure | 160 panels | 320 panels | distance from the low-speed solver's -0.579 |
|---|---|---|---|
| XFOIL's equations | -0.780 | -0.712 | 0.201, 0.133 |
| own equations, `edge_wake` off | -0.830 | -0.751 | 0.251, 0.172 |
| own equations, `edge_wake` on | **-0.597** | **-0.592** | **0.018, 0.013** |

- **X1:** inside 0.04 with the setting for both panel numbers, outside without. The missing wake sources in the closed edge are the cause of the panel method's stand-apart at condition 1.
- **X2:** conditions 2 to 6, mean distance from the low-speed solver's lowest pressure: 0.0130 and 0.0115 without the setting (160, 320 panels), 0.0002 and 0.0002 with it.
- The angle at the same lift falls by 1.04 and 0.71 degrees at condition 1 (160, 320 panels) and by 0.11 to 0.61 at the others. 160 and 320 panels now agree to 0.015 degrees at condition 1, against 0.35 before.
- Against the low-speed solver, counted as in the page's table (its `run.sh` offsets +0.45, -0.58, -0.63, -0.14, -0.75, -1.00 taken off; they bring the XFOIL row back to the table's 2.10 degrees): with the setting, 320 panels, 1.26, 1.10, 0.53, 1.20, 0.71, 0.80 against 1.21, 1.18, 0.59, 1.27, 0.79, 0.87. So +0.05 degrees at condition 1 and -0.07 to -0.08 at the others; before, up to +0.90.

**12:59, 2 January. The published page of C97 (`designs/hydrofoil_C97/README.md`, line 63) quotes the panel method with the old fault.** `c97_page.jl` computes the six positions of the page again (drawing files, strips at 0.01 chord, required lift, and the angle 0.25 degrees lower and higher), with and without the wake sources, 160 and 320 panels. It is a description for the page, no rule is attached; the page gets what comes out, whatever it is.
- **Read 13:04** (`results/c97_page.txt`). At the required lift there is room at all six conditions (320 panels: 0.0173, 0.0037, 0.0032, 0.0112, 0.0030, 0.0281). With the angle 0.25 degrees too high: -0.0004, 0.0001, -0.0001, 0.0078, -0.0005, 0.0236; at condition 1 with 160 panels -0.0134. So the third method confirms the section at the required lift and leaves nothing of the 0.25 degrees at conditions 1, 2, 3 and 5. The old figures had looked better at conditions 2 to 5 and bad at 1. The page says so now (branch `panel-edge`).
- To be changed after both merges: the validation pages `hydrofoil_three_solvers` ("the cause has not been found") and `hydrofoil_c97_two_solvers`.
- **13:26.** The whole panel suite on the merged state: 28 sets, 1,063 of 1,063 checks (`results/suite_panel_edge.txt`). Committed as ea3f73d on branch `panel-edge`. Still to do: the app's own tests on the merged state, review Q's second part, push, the user's word.

## The count read, 13:59, 2 January (`read.jl`, `results/rules.txt`; `worst.jl`, `results/worst.txt`)

- **N1:** 28 of 40 cases have a limit. Without one: **all twelve cases with a closed edge** (C97, NACA 66 modified, E387; E387 at 2 degrees without strips has one, so eleven of the twelve) and NACA 2412 with the flap at +10, 0 degrees, free, where one of the three solves did not settle. Expected were C97 alone and perhaps the flap at 20 degrees: wrong, the closed edge decides.
- **N2:** only 480 panels with edge share 0.6 or 1.2 meet every limit. **N3:** they take 25 to 32 times the time of 160 panels, so they can be an option, not the default. **The default stays 160 panels at 0.15.**
- **What 160 panels at 0.15 give** (largest distance from the limit): plain sections, 17 cases: lift 0.3 %, drag 0.8 %, lowest pressure 0.005. Flaps, 11 cases: lift 1.0 %, drag 2.7 %, **lowest pressure 0.09**: the suction at the hinge comes out too weak. 240 panels: drag 1.1 %, lowest pressure 0.06 with flaps, twice the time.
- **N4** is answered by the cause found at 09:37: a closed edge, and the cure, not a mark on the result.

## Recount of the closed sections with the cure, registered 13:59, before the run

Cases 13 to 16 and 33 to 40 (E387, C97, NACA 66 modified), the same settings, package of branch `panel-edge` (`T/cp1`), results in `results_cure/`. Rules N1 to N3 as above, then N2 and N3 over all 40 cases, the twelve taken from the recount.
- **Expected:** at least ten of the twelve have a limit; the choice stays at 480 panels because of the flaps.
- If fewer than ten have one, the cure is not the whole story for these sections, and the README says for which.

**The recount read, 2 January, 15:39 machine clock** (`julia read.jl results results_cure`, `results/rules_cure.txt`).
- **Limits: 8 of the 12 closed cases have one (before the cure 1 of 12); at least ten were expected, so the expectation is missed.** The four without: C97 at 0 and 1 degrees with free transition, E387 at 6 degrees, free and with strips.
  In all four the same single solve did not settle: 480 panels with edge share 1.2, last panel 0.0005 chord. The two other spacings at 480 panels settle and agree: C97 at 1 degree lift 0.56154 and 0.56181, at 0 degrees 0.47923 and 0.47994;
  E387 at 6 degrees 1.0497 and 1.0519 (free), 0.9991 and 1.0036 (strips). By the rule they count as without a limit, and so they stay.
- **What the cure gives:** C97 at 1 degree, free: lift at the three spacings of 160 panels 0.5569 to 0.5588, at 480 0.5615; before it ran from 0.45 to 1.58 over the same six settings, three of them not settled.
- **N2, N3 over all 40 cases:** 35 have a limit. Only 480 panels with edge share 0.6 meet every limit, at 20 times the time: an option, not the default, as before. **160 panels at 0.15 stay the default.**
- **For the README:** last panels below about 0.001 chord need not settle on closed sections; 160 panels are within 1 % in lift there as well.
- **Done 15:47 machine clock:** the README says it (section "How many panels", branch `panel-edge` 7a07a98).
