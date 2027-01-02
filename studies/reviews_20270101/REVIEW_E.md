# Review E: the default boundary-layer equations of JXfoil

01 January 2027, 15:11 (Madrid time, from `date`). Reviewer: letter E, independent of the author.

**Verdict: ACCEPT WITH CHANGES.** The comparison with measurements is reproduced and it holds on ten further sections that the author had not used. Keep the default. Before it is relied on: make the solver refuse its false converged answers (finding 1), correct the drag formula above Mach 0 (finding 2), and correct what the text says about the source, the limits and the missed target (findings 3 to 5).

## Scope

Repository main 73f5227, `third_party/JXfoil` (the change came with 8ed5a1a, 28 December 2026), study folder `validation/nfoil_review_20261228`. Everything was run with the unchanged package, one Julia process, two threads. "Old" = XFOIL's equations (`equations = :xfoil`), "new" = the default.

Two departures from the rules. I read the author's log, with its figures, before my own recomputation, not after it; my figures come from the raw polar files with my own script all the same. I typed `python --version` once by mistake; nothing was done with Python.

## What was recomputed

| Claim | Author | Mine | Verdict |
|---|---|---|---|
| Number of cases, none double | 24 | 24 (12 sections, 2 Reynolds numbers each) | reproduced |
| Largest lift, mean size of the error, old to new | 20.9 to 10.0 % | 20.87 to 10.01 % | reproduced |
| Largest lift, mean error | +20.9 to +9.4 % | +20.87 to +9.35 % | reproduced |
| Range | +2 to +41; -5 to +25 | +1.8 to +41.0; -5.1 to +24.7 | reproduced, but see finding 1 |
| Cases within 10 % | 4; 13 | 4; 13 | reproduced |
| Angle of the largest lift, mean error | +3.8; +1.7 deg | +3.82; +1.74 | reproduced |
| Smallest drag, mean error | -13.2; -2.2 % | -13.21; -2.23 | reproduced |
| Smallest drag, mean size | 13.2; 3.9 % | 13.21; 3.89 | reproduced |
| Lift 5 deg or more below the stall | changes by less than 1 % on average | -0.83 % on average, -2.6 % at most (NACA 4421) | reproduced |
| `equations = :xfoil` gives XFOIL's results | yes | yes: within 0.0001 in lift and 0.00001 in drag of every stored XFOIL reference; within 0.0007 in lift and 0.10 % in drag of polars I made with the XFOIL program itself (five sections of 9 to 24 %, 0 to 20 deg) | reproduced |
| Measured values | 24 pairs read from NACA Report 824 | 14 of 24 read again: all within 0.02 in lift and 0.0001 in drag | reproduced (same report, not another tunnel) |
| "RFOIL's shear-lag function (van Rooij 1996)" | README, source | not van Rooij's formula | **not reproduced**, finding 3 |

By group, mean size of the error of the largest lift, old to new: Reynolds number about 3 million 22.4 to 11.1 %, about 6 million 19.3 to 8.9 %; thickness 9 to 12 % 13.5 to 7.3, 15 % 19.1 to 7.7, 18 % 24.5 to 11.1, 21 % 32.8 to 17.4. The error that remains is nearly always too much lift. Worst: NACA 0009 at 6 million +24.7 %, NACA 23021 at 3 million +23.1 %.

**Was the list fixed first?** The file times agree with the log (readings 21:29:41, first held-out result 21:30:51 on 28 December). But everything entered the repository together at 23:10, so the order cannot be proved from outside. The constants did not change afterwards; only the check of the answer did, after looking at held-out cases. The list leaves out sections of the same report that are just as suitable: 0006, 1408, 1410 (thin), 2424, 4424, 23024 (24 %) and all the laminar 6-series. I ran these.

## Sections of my own choosing (none of the 24, none of the author's seven for choosing)

Readings of the measurements were written down before the runs (`E/measured_E.csv`, `E/lowre.csv`). Free transition, N = 9, 1-degree steps, the author's definition of the largest lift.

**Reynolds number 2 to 6 million: ten sections, 21 cases** (NACA 1408, 1410, 2424, 4424, 23024, 64(1)-212, 64(2)-415, 63(3)-418, 65(2)-415 from NACA Report 824; GA(W)-1 from NASA TN D-7428).

| | old | new |
|---|---|---|
| Largest lift, mean error / mean size / worst, % | +21.3 / 21.3 / +44.4 | +8.9 / 10.4 / +24.6 |
| of these, the four laminar 6-series sections | +13.5 / 13.5 / +26.8 | +1.9 / 4.2 / +10.9 |
| GA(W)-1 | +10.6 / 10.6 / +15.3 | -0.6 / 3.9 / -6.8 |
| NACA 1408 and 1410 | +19.0 / 19.0 / +30.6 | +14.0 / 14.0 / +24.6 |
| NACA sections of 24 % thickness | +38.6 / 38.6 / +44.4 | +19.7 / 19.7 / +23.2 |
| New equations nearer to the tunnel | | 19 of 21 cases |
| Angle of the largest lift, mean error, degrees | +3.9 | +2.1 |
| Smallest drag, mean size of the error, without GA(W)-1 (its tunnel values rise with the Reynolds number): NACA 4/5-digit; 6-series | 12.7; 9.8 | 4.4; 2.9 |
| Drag at 94 measured lifts (11 sections, with the 0006), mean error / mean size, % | -16.6 / 16.6 | -1.5 / 5.1 (worse in 4 of 94) |
| The same for 53 points of six of the author's sections | -22.1 / 22.1 | -7.8 / 7.9 (worse in none) |

So the headline of the author (20.9 to 10.0 %) repeats almost to the figure (21.3 to 10.4 %) on sections that had no part in it, and the drag at low and medium lift, which the README does not give, improves even more clearly. The two cases in which the new set is farther from the tunnel in lift: 64(1)-212 at 3 million (-6.0 against +3.8 %) and GA(W)-1 at 5.7 million (-6.8 against +4.1 %). Just below the stall the new drag can be too high (GA(W)-1, lift 1.70: +32 %; 65(2)-415, lift 1.29: +21 %).

Outside these means: the NACA 0006, where neither set gives a usable largest lift (measured 0.86 at 6 million; old 1.48; new 1.30 at the last angle that converges); and DU 91-W2-250, whose computed lift creeps upward to 24 degrees in both sets (at 24 degrees: old +15.5 %, new +2.7 %; NFoil's author used DU sections to choose the set, so it is no independent case).

**Lift slope.** Unchanged within about 1 % up to 18 % thickness; 1 to 4 % lower at 21 to 24 %. That is the right direction: Report 824 (figure 38) gives about 0.098 per degree at 24 % thickness and 6 million; old 0.108 to 0.111, new 0.104 to 0.109.

**Reynolds number 100 000 to 300 000: three sections, nine cases** (E387, FX 63-137, SD7037; University of Illinois). The README's table does not cover this range. Drag at 61 measured lifts: mean size of the error 18.1 to 12.4 %, worse in 4, all at the lowest lifts (SD7037: +2 to +23 % at 102 000, +1 to +21 % at 204 000). Largest lift: no clear gain. Without the false answer of finding 1 the mean size goes from 6.5 to 5.9 % (eight cases); with it, one case reads +60 %. (Corrected in the follow-up at the end: these figures rest on the obsolete 1995 tables.)

## Robustness

- **Panel count** (120, 160, 200, 260 panels; NACA 0009, 4415, 4421 at 3 million, both sets): the largest lift moves by at most 0.015 (0009, new) or 0.024 (0009, old), elsewhere by 0.004 at most; lift at 4 degrees by at most 0.3 %, drag by at most 1.3 %. The new set is no more sensitive.
- **Starting angle and direction** (NACA 4415, 4421, 23018, 63(3)-418; 8 to 20 degrees, going up, going down, and each angle alone): no difference above 0.005 in lift, in either set.
- **Convergence.** Author's stored polars: 9 unconverged points of 696 (old) against 11 (new). In my runs the new set is lost earlier on thin or sharp-nosed sections: NACA 0006 at 3 million from 10 degrees (old: from 11), at 6 million from 14 (old: from 17); GA(W)-1 loses two angles past the stall at each Reynolds number against none. Isolated lost angles below the stall: two in each set (new: GA(W)-1 at 1 degree and 5.7 million, 65(2)-415 at 12 degrees and 3 million; old: 64(2)-415 at 3, 63(3)-418 at 16, both at 6 million). Lost points are marked as such.
- **Jumps.** In the author's stored polars none below the stall with the new set, one with the old (23018 at 12 degrees). Near and past the stall two false answers under the new set, none under the old: finding 1.

## The formulas

- Equilibrium locus (A = 6.75, B = 0.83), its equilibrium shear stress, the slip speed and the drag correction are coded as NFoil publishes them; the coded drag factor equals the published one to 1e-14. I could not obtain the 1996 and 2016 originals, so these constants are confirmed only through NFoil's paper.
- Derivatives: 4000 random states per set of equations against central differences, median difference 2e-10; the new term (change of the lag factor with the shape parameter) is there and right. The second, separate coding of the same equations agrees to 2e-7. In both sets about 0.1 % of the entries differ by more than 5 % (at a switch inside XFOIL's own relations or from rounding, not traced; the change did not cause it). The interval in which transition occurs was not checked alone.
- The switch is complete for free and forced transition, wake, fixed lift and its types, hinge moment (pressure only) and the derivative solver. Only the old uncoupled route (`solve_viscous_case(...; legacy = true)`, `viscous_solver.jl:9489-9512`) keeps XFOIL's drag formula under the new default. Small.

## Findings, most serious first

**1. Impossible answers reported as converged (wrong result).** `src/viscous_solver.jl:15363-15369`. NACA 0009, 6 million, 19 degrees, default settings: lift 2.030, drag 0.0201, `converged = true`, from a polar and from a single call alike. At 18.75 degrees the solver gives 1.221, at 19.25 degrees 0.951; XFOIL's equations give 1.708 with drag 0.042. `falseans.txt` shows how it happens: the walk in steps of 1/8 degree finds 0.966 with drag 0.173, which fits its neighbours; no second solve confirms it; the full climb is refused; and line 15369 then returns the one-step solve from 18 degrees, the very answer the walk contradicts. Second case: E387 at 204 000, 13 degrees: lift 1.860, drag 0.0085, after 1.448 and 0.064 at 12 degrees. The first case stands in the author's own final data (`results/held_0009_rfoil.csv`, 6 million, 19 degrees) and the log does not mention it. The author's "first maximum" hides it; whoever takes the highest point of the polar gets +56 %. The test for this kind of answer (`test/runtests.jl:709`) runs XFOIL's equations only, so the default is not covered. Suggested: prefer the finer walk, refuse a sudden gain of lift as line 15353 refuses a sudden loss, or return "not converged"; test both cases under the default.

**2. The drag correction fades with the Mach number (wrong result above Mach 0).** `src/viscous_solver.jl:11572` and `11578`. The relation for the entrainment shape parameter is for the kinematic shape factor (NFoil uses that); the code puts in the compressible one. NACA 0012, 0 degrees, 3 million: the correction is +9.1 % at Mach 0, +4.4 % at 0.3, +2.0 % at 0.5, +0.9 % at 0.7; with the right factor it stays near +9 %. The computed drag therefore falls from 0.00555 to 0.00545 between Mach 0 and 0.3, while XFOIL's equations rise from 0.00508 to 0.00522. It affects the keyword `mach` and the types that set a Mach number; Airfoil Lab runs JXfoil at Mach 0 only.

**3. Wrong source for the lag formula (misleading).** `README.md:154` and `src/viscous_closure.jl:6-8` call K = 4.625 - 0.975 tanh(0.8 Hk - 4.48) RFOIL's function of van Rooij 1996. It is the newer formula of TNO's report 2025 R12861 (equation 3.7), which the code matches to four decimals. The same report gives the original as 4.65 - 0.95 tanh(0.275 Hk - 3.5); QFoil quotes another form of it. They are not alike: at a shape parameter of 5.6 the code has 4.63, the original by TNO 5.56, QFoil's 3.91. NFoil's own documentation says the set "is not RFOIL, and it has not been compared with it"; RFOIL also changes other relations. The name `:rfoil` and "RFOIL's equations" promise too much.

**4. What the README leaves out (misleading by omission).** `README.md:154-172`. The table is right and "still too high on most sections" is honest. Missing: the author's own acceptance limit was a mean error within 4 %, and +9.4 % missed it (`PLAN.md:72` of the study folder; the user then chose the default); all 24 cases come from one tunnel and from the NACA 4- and 5-digit families, at 3 and 6 million; sections of 24 % are +15 to +23 % high, the thin NACA 1408 +14 and +25 %, the NACA 0006 about +50 % at 6 million; Reynolds numbers below 2.6 million and Mach numbers above 0 are not among them; the limits the drag correction was published with (before the stall, trailing edge below 3 % of the chord) are neither stated nor enforced.

**5. Airfoil Lab's README and pages say nothing (misleading by omission).** `apps/airfoil_web/README.md` has no word on the changed equations, and the list of solvers still calls the program "JXfoil (Julia clone)" (`static/scripts/app.js:216`). Since 28 December the app's JXfoil drag is 6 to 34 % higher (on the 24 cases, at lifts of 0.2 to 1.0) and its largest lift about a tenth lower than in older studies, and a comparison of JXfoil with XFOIL (`README.md:141`) now shows a difference of equations, not of programs. One paragraph and a line in the result would do.

**6. Too much drag at very low Reynolds numbers and low lift (small to middling).** `src/viscous_solver.jl:11565, 11578`. The correction grows without limit as the wake's shape factor nears 1, and at 1.01 it is stopped only by a guard meant for something else. NACA 0012, 0 degrees, 100 000: the factor is 1.54 and the drag rises from 0.0169 to 0.0260. Measured evidence in the same direction: SD7037 above.

**7. Small.** (a) `viscous_solver.jl:595-609` compares the corrected drag with 0.8 times the uncorrected formula, so this guard against false wakes is weaker under the default. (b) The stored XFOIL references in the tests are one section, the NACA 0012, up to 9 degrees; the agreement I found on five others is not protected by a test. (c) The uncoupled route named above keeps the old drag formula.

## Not checked

The full test suite; the originals of van Rooij 1996 and Ramanujam and others 2016; measured values against a second tunnel (I found none at these Reynolds numbers that I could open; NASA's server did not answer); forced transition against measurements; Mach above 0 against measurements; controls and flaps with the new equations; the quality of the choice itself on the author's seven sections; the time figures.

## Files

Folder `E/`: `recompute`, `derivs`, `parity`, `xfcmp`, `wake`, `own`, `own_read`, `lowre_read`, `robust`, `falseans` (each `.jl` with its printed `.txt`; "exit 124" marks a run stopped by my ten-minute limit, what was cut off and mattered was run again; the output of `own` is in `own_chain*.txt` and `final_reads.txt`), `own/` (all polars), `sections/` (coordinates), `xf/` (XFOIL's own polars). Sources on the web: TNO 2025 R12861 (publications.tno.nl), QFoil's theory pages (docs.qblade.org), NASA TN D-7428, University of Illinois low-speed data (m-selig.ae.illinois.edu).

## Follow-up: the cure

02 January 2027, 00:19 (Madrid time, from `date`). Branch `review-panel`, commits 4d2701b and a86deb9, compared with main 8b8047f.

**Verdict: DO NOT MERGE as it stands.** The two reported false answers are refused, but two more, 0.4 % away in Reynolds number, are still accepted. Nothing was found worse than on main except one plausible answer that is now refused. The other corrections (drag above Mach 0, README, source of the lag formula, new XFOIL references) are right and could go in without the change of the check.

### False answers found

All with the default equations, N = 9, free transition, Mach 0. "From" is the accepted angle before, as in a sweep from below.

| Section | Reynolds number | Angle | Lift | Drag | Angle before: lift, drag | main | branch |
|---|---|---|---|---|---|---|---|
| NACA 0009 | 6 000 000 | 19 from 18 | 2.0302 | 0.02013 | 1.5680, 0.04342 | accepted | refused |
| E387 | 203 800 | 13 from 12 | 1.8600 | 0.00846 | 1.4481, 0.06420 | accepted | refused |
| E387 | 203 000 | 13 from 12 | 1.7554 | 0.02893 | 1.4476, 0.06403 | accepted | **accepted** |
| E387 | 203 000 | 12.75 from 12 | 1.8380 | 0.01042 | 1.4476, 0.06403 | accepted | **accepted** |

(The first report rounded 203 800 to 204 000.) At 203 000 the branch itself gives 1.4385 at 12.25 and 1.3833 at 12.5 degrees, with drag 0.065 and 0.067, so the lift is already falling there. The measured largest lift is 1.225 (203 100).

Around the two reported points, on the branch:

- **NACA 0009, 19 degrees from 18**, 5.7, 5.9, 5.95, 6.0, 6.05, 6.1 and 6.3 million: no false answer. Accepted at 5.95 million (0.9655, drag 0.173, plausible), refused at the others. At 6 million 18.9 and 19.1 degrees are accepted (0.966 both); 19 from 18.5 is refused. Single calls at 19 degrees: 5.95 million accepted (0.9655), 6.0 and 6.05 million refused.
- **E387, 13 degrees from 12**: 199 000, 203 800, 204 000 and 205 000 refused; 202 000 and 208 000 accepted with plausible values (1.2076 and 1.2012, drag 0.077 and 0.078); 203 000 false. At 203 800, 12.9 and 13.1 degrees are refused. Single calls at 13 degrees: 203 000 accepted with 1.2610 and drag 0.0663 (plausible), 203 800 and 204 500 refused.
- **The sweep function itself** (`solve_coupled_polar_viscal`, E387, 203 800, 9 to 14 degrees) agrees with the sweep by hand: 9 to 12 accepted, 13 and 14 refused.

### Cause

`third_party/JXfoil/src/viscous_solver.jl:15388`: `jump(full) && !same(direct, full) && (full = _as_unverified(...))`. The jump is recognised, and then excused when the solve from rest gives the same answer. At 203 000 it does (`cure/trace_203000.txt`, `cure/shape_new.txt`):

- 13 degrees: from rest, from the neighbour and the full climb all give 1.7554; the walks in steps of 2, 1/4, 1/8 and 1/16 degree are all lost.
- 12.75 degrees: the same three give 1.8380; **the walk in steps of 1/4 finds 1.3440 with drag 0.0719, which fits the curve, and is thrown away** because no second solve confirms it.

The comment above the line says that agreement with the solve from rest makes the jump credible. These two cases disprove that. Two further gaps, seen in the code only, no false answer found through them: the earlier returns (lines 15371 to 15380) and `check = :always` and `:never` (line 15358) never reach the test.

The branch's new test covers one Reynolds number and one angle for each section. It passes with this fault in place.

### What tells a false answer from a right one

Counted on all stored polars from before the cure (`cure_rules.sh`, `cure/rules.txt`): 2,439 accepted angles from 0 degrees up, each compared with the accepted angle below it. Two are the known false ones. The other 2,437 I take as right because nothing in them looks suspicious; they were not each compared with a measurement. "Caught" counts the four false answers of the table.

| Property | False caught | Right ones it would refuse |
|---|---|---|
| Lift gain above 0.12 a degree | 4 of 4 | 70 |
| above 0.13 (near the branch's rule of 1.1 times the frictionless gain) | 4 of 4 | 15 |
| above 0.20 (about 1.8 times the frictionless gain) | 4 of 4 | **0** |
| Lift rises and drag falls, by any amount | 4 of 4 | 93 |
| Lift rises and drag falls by more than 10 % | 4 of 4 | 2 (NACA 23012, 6 million, 1 degree, both sets) |
| Lift rises and drag falls by more than 25 % | 4 of 4 | **0** |
| Same answer from several starts | **0 of the 2 at 203 000** | not countable, single solves are not stored |
| Boundary layer on the upper surface | does not separate them | not countable, not stored |

The four false answers gain 0.46, 0.41, 0.31 and 0.52 a degree, and their drag falls to 0.46, 0.13, 0.45 and 0.16 of the value before. The largest gain among the right ones is 0.166. On the boundary layer: the false answer at 12.75 degrees is attached everywhere (largest shape factor after transition 2.7), but so is the right one at 12 degrees (2.4); the false one at 13 degrees has a separated stretch from 18 % of the chord.

Where the two good properties do not hold:

- **Downwards.** Coming from a stalled angle above, a right recovery also gains lift and loses drag: 59 such pairs are stored. The comparison must be with the angle nearer zero lift, whatever the direction of the sweep.
- **A false neighbour.** From a false 12.75 to a false 13 degrees the lift falls and the drag rises; neither property sees it.
- **High lift with high drag.** At 205 000 a refused state has lift 1.774 and drag 0.117. Falling drag alone would miss such an answer, so both properties are needed.
- **Evidence.** Four false answers on two sections, and the limits were chosen after seeing them. Stored angles are 1 degree apart; steps of 1/4 degree are untested, and there a limit per degree may refuse right answers.

### What a cure must do

1. Apply one test, at one place, to every answer about to be reported as converged, whichever way it was found and for every `check` setting that promises a check. No exception for solves that agree.
2. Compare with an accepted angle nearer zero lift, itself tested in the same way; compute one if the caller's neighbour lies above or is missing.
3. Refuse if the lift gains more than about 1.8 times the frictionless gain, or if the lift rises while the drag falls by more than a quarter.
4. Before refusing, try the other answers already in hand against the same test (at 12.75 degrees this recovers 1.3440).

Its test should contain:

- **Must not be accepted as false:** E387 at 203 000 (12.75 and 13), 203 800 (12.9, 13, 13.1), 204 000, 204 500 and 205 000 (13); NACA 0009 at 5.7, 5.9, 6.0, 6.05, 6.1 and 6.3 million (19), and at 6 million 19 from 18.5, 20 and 21.
- **Must stay accepted:** E387, 13 degrees, at 202 000 (1.2076) and 208 000 (1.2012), and the single call at 203 000 (1.2610); NACA 0009 at 5.95 million, 19 (0.9655), and at 6 million, 18.9 and 19.1 (0.966).
- **A scan, not only points:** E387 from 195 000 to 215 000 in steps of 1 000, 11 to 14 degrees; NACA 0009 from 5.5 to 6.5 million in steps of 50 000, 17 to 21 degrees; steps of 1, 1/2 and 1/4 degree, upwards and downwards, and single calls. The assertion is the property, not a stored number.
- **The stored polars:** no right answer lost; both sets of equations.
- **Points the author has not seen,** chosen by the reviewer after the cure is written, because each patch so far was tested only where the last fault was found.

### Right answers refused, and the count

**1,502 of 1,504 is right; 1,484 of 1,486 I could not reproduce.** Counted: every pair of Reynolds number, set of equations and angle that is present both in my polars from main and in the author's repeat on the branch, for my 14 sections (not 13; DU 91-W2-250 was not repeated). "The same" means equal lift (within 0.00002), drag (within 0.000002) and accepted or lost state; lost angles are counted too. XFOIL's equations 774 of 774, default 728 of 730. The two that differ are the E387 at 203 800: 13 degrees (the false answer, now refused) and 14 degrees (lost before and after, other numbers). The author's count is 18 rows short; perhaps it was made before the last file was complete, which I did not establish.

The 24 held-out cases (12 sections, default equations only): 691 of 696 the same. All five differences are the NACA 0009 at 6 million: 19 degrees, the false answer, refused; **20 degrees, 0.887 with drag 0.230, plausible, accepted before and refused now**, because its neighbour is gone (on the branch it is refused from 18 degrees and as a single call too); 21 to 23 lost before and after. Eleven of these twelve sections were repeated with the first commit only, the NACA 0009 with both.

So one plausible answer is lost over both sets, and no lost angle became accepted. The refusals at 19 degrees, 6.05 and 6.3 million (0.967 and 0.969, plausible) are not new: main refuses them too.

### The other findings, and what else the difference touches

- **Ordinary answers, XFOIL's equations: unchanged to the last printed digit** in 25 of 25 cases (`cure_bits.jl`; three sections, -3 to 14 degrees, Reynolds numbers 200 000 to 6 million, Mach 0.3 and 0.5, forced transition, one fixed lift). The changed check does apply to XFOIL's equations as well, near the stall; there the evidence is the 774 of 774 above, to the stored digits. For the default equations I compared stored digits only.
- **Finding 2, drag above Mach 0: cured.** NACA 0012, 0 degrees, 3 million: the default's drag is 9.1, 8.9, 8.8 and 9.0 % above XFOIL's equations at Mach 0, 0.3, 0.5 and 0.7 (before: 9.1, 4.4, 2.0, 0.9). NACA 2412: 10.0 to 10.9 % from Mach 0 to 0.7.
- **Findings 3, 4 and 5: cured.** The README should also say that false answers near the stall are still possible, until they are not.
- **Finding 6** (too much drag near zero lift at low Reynolds numbers): stated in the README, code unchanged. **Finding 7:** (b) cured, and the ten new reference values equal my own XFOIL runs; (a) and (c) unchanged and not mentioned. Small.

### Correction of my own first report

My low-Reynolds comparison used the University of Illinois' tables of 1995, whose drags the university replaced in 1997. Against the 1997 tables (`cure_lowre.sh`, 61 measured lifts) the mean size of the drag error is 11.1 % with XFOIL's equations and 7.1 % with the default, which is worse at 11 of the points, not 18.1 and 12.4 % and 4 points. For the largest lift I had taken the last point of each drag run; with the measured maxima the mean size over eight cases is 3.9 % with XFOIL's equations and 6.1 % with the default, so the default is worse there, not equal. The branch's README has the right figures.

### Not checked

- The map of the E387 over the Reynolds number (planned at eight more values from 195 000 to 215 000, 13 degrees): not run, all series were stopped. There may be more false answers between the values above.
- The NACA 0009 sweep function and the downward sweep; sweeps in steps of 1/2 degree; main at 20 degrees as a single call; `check = :always` on other cases.
- The December sections with XFOIL's equations on the branch; the default equations digit by digit.
- The package's test suite on the branch: read, not run.
- The proposed limits on any case outside the stored polars and the four false answers.

Files: `E/cure_*.jl` and `.sh`, output in `E/cure/`, `E/cure_count.txt`. The logs `cure/chain*.log` show which runs were stopped ("exit 124" is my ten-minute limit). The branch's source did not change while I worked (checksums in `cure/source_md5_start.txt`).
