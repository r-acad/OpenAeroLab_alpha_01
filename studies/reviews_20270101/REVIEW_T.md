# Review T: false answers near the stall in the panel method, second version (worktree re2, d01f939 and ec664cf on a86deb9)

Started 2 January 2027, 15:06; last run ended 17:47; written from 17:48 (this machine's clock).

**Verdict: NOT ACCEPTED as it stands.** Rule P7 is not met: one false answer on a section the author has not used. The author's own scans hold more, which his judge lets through. Nearly all of them come in by one door in the code, so the cure can be small (section 5). The idea of the test is right, and the worst known false answers are gone.

Words used here. "Public version" is main 8b8047f. "Top" is the largest lift of the curve. "Frictionless lift" is the lift without boundary layer. A "false answer" is a converged solution that no real flow has: too much lift and too little drag for a section that has begun to stall. An answer is "accepted" when it is returned as converged. Inside one checked solve the code makes several "inner solves": **from rest**, **walks** in small steps from the angle before, a **climb** from zero, and the **lone solve**: one start from the answer one degree lower. Lines without a file name are those of `third_party/JXfoil/src/viscous_solver.jl` in re2.

## 1. Scope, and how blind my judge was

Read: the changed code, its tests, the README text, both registrations, and the two functions that Airfoil Lab calls. Run: 362 solves of my own (P7), 106 of them also with the public version, and traces, app runs and timings. Scripts, points and output are in `T/`.

- **The judge was written after I had seen the author's stored scans.** What I found there shaped it. Its verdict on those scans is therefore a finding, not a blind test. On my own sections it is blind: judge and points were frozen at 15:26, before any of my points went through the changed code (`T/JUDGE_AND_POINTS.md`, sections 1, 3 and 4).
- I corrected one clause of the judge before that moment, because raw solves showed that it called a right answer false.
- The judge does not use the code's test. It calls an answer FALSE when lift comes back and drag falls although the angle grows, compared with all accepted answers at the same section and Reynolds number. **Grade 1**: lift at least 0.9 of the top (a stalled section reported as if it still flew). **Grade 2**: a jump between two stalled flows.

**Departures from the rules.** From about 15:24 to 15:27 five of my processes ran instead of four. Short reading scripts ran beside the four at times. I stopped only processes whose numbers I had recorded. I first looked for points with unchecked solves, and ended that search early to save time.

## 2. What I recomputed

| Claim | Author's figure | My figure | Verdict |
|---|---|---|---|
| P1a, new grid | 280 tasks, 2,800 solves, 1,846 accepted, 0 false, 62 false ones refused | the same, with his bounds | reproduced |
| P1a by my judge | 0 false | **14 false solves at 4 points** (grade 1: 7 solves, 2 points) | **does not hold** |
| P1b, old grid | 44 tasks, 664 solves, 430 accepted, 0 false, 11 refused | the same, with his bounds | reproduced |
| P1b by my judge | 0 false | **2 false solves at 2 points**, both grade 1 | **does not hold** |
| Price on the old grid | both 418, neither 201, only first version 33, only second 12 | the same | reproduced |
| P3, named points | missed in 2 of 6 | the same two; the public version gives both right (1.2076 and 0.9659) | reproduced |
| P4, stored polars | 2,218 unchanged, 6 lost of 2,224 (2.70 in 1,000) | the same | reproduced, see finding 8 |
| P5, XFOIL's equations | 25 lines identical | read only | not checked |
| P6, ordinary upward polar | open | five polars: 112 inner solves and 107 walks in **both** versions | no extra work |
| P7, unseen sections | open | 269 accepted answers, **1 false (grade 1)** | **NOT MET** |

### P7

50 tasks, 362 solves, 269 accepted. 16 sections, one of them also with a flap at 10 degrees: NACA 0004, 0005, 0008, 0010, 0018, 2406, 2408, 4406, 4409, 6409, 23009, 64-206, 63-412, 66(mod)-312, NLF(1)-0416, S805. Upward, downward and single calls. 83 of the accepted answers lie 0.05 or more below the top.

**The false one: NACA 2408, Reynolds number 200,000, 10.0 degrees, downward sweep in half degrees: lift 1.289, drag 0.0372.** At 9.5 degrees it is 1.120 and 0.0509, which is also the largest accepted lift before. The solve from rest does not converge there, and all walks are lost. The public version gives the same false answer.

No false answer with other transition settings (N = 4, 12, trip), Mach 0.3, XFOIL's equations, `check = :always`, the flap, or negative angles. These were 5 to 12 solves each: a look, not a proof. At negative angles only 4 of 12 were accepted.

### False answers in the author's stored scans, by my judge

| Scan | Case | Accepted | What lies around it | Solves | Grade |
|---|---|---|---|---|---|
| P1a | NACA 0009, 5.525 million, 19.10° | 1.635 / 0.0450 | 1.477 / 0.0553 at 18.10°; top 1.591 | 5 | 1 |
| P1a | NACA 0009, 6.175 million, 19.35° | 1.590 / 0.0564 | 0.701 / 0.156 at 19.10° | 2 | 1 |
| P1a | E387, 201,500, 13.85° | 1.037 / 0.0825 | 0.962 / 0.129 at 13.60° | 2 | 2 |
| P1a | E387, 209,500, 14.10° | 1.170 / 0.0791 | 1.002, drag up to 0.116 | 5 | 2 |
| P1b | NACA 0009, 5.55 million, 19.25° | 1.515 / 0.0694 | 0.697 / 0.156 at 19.00° | 1 | 1 |
| P1b | E387, 200,000, 13.25° | 1.504 / 0.0503 | 1.208 / 0.0773 at 13.00°; top 1.446 | 1 | 1 |

(lift / drag.) The author's judge misses them because its bounds leave a gap. E387: right answers reach 1.45, but false starts only at 1.55. NACA 0009: 1.62 and 1.75. 188 more accepted answers are doubtful by my judge (162 and 26); I do not count them as false.

### The three suspects: does an independent start reach the same answer?

**No, in none of the three. Every independent start that converges on the same panels gives a much lower lift.**

| Case | Accepted | From rest | Slow walk (1/8°) | Other panel numbers |
|---|---|---|---|---|
| NACA 0009, 5.525 million, 19.10° | 1.635 | **0.695** (converged; also at Reynolds number ±1 %) | 0.945 | 240 panels: 0.673 |
| NACA 0009, 6.175 million, 19.35° | 1.590 | 1.047, not converged; 0.698 converged at 1 % lower Reynolds number | 0.953 | 200 panels: 0.724 |
| E387, 200,000, 13.25° | 1.504 | **1.201** (converged) | lost | 200 panels: 1.234 |

For the E387, solves from rest at Reynolds numbers 1 % away give still worse false answers (1.74 and 1.72).

## 3. Findings, the most serious first

### Wrong result

1. **The lone solve is believed on its own word (lines 15462 to 15464).** When nothing else agrees, one start from the answer a degree lower is returned if it passes the test.
   - It gave the P7 false answer, all four grade 1 points in the author's scans and one of the two grade 2 points (`T/out/trace_*.txt`). The other grade 2 point is the solve from rest, taken alone at line 15467.
   - In P7 it gave 8 of the 265 accepted answers whose inner solve I recorded. My judge flags 5 of the 8.
   - At three of the four grade 1 points the solve from rest had converged to a lower lift and passes the test too (NACA 0009, 5.525 and 5.55 million: 0.69; E387, 200,000: 1.20). It is passed over, because line 15464 comes before line 15467.

2. **Airfoil Lab can still show a refused answer as converged** (`solve_coupled_case`, lines 9744 to 9836; called from `apps/airfoil_web/src/backends/jx_backend.jl:418` and `:452`). I ran the app's own file:

   | Case | Checked solve | What the app receives |
   |---|---|---|
   | sound: NACA 0012, 3 million, 10° | accepted | 1.1107 / 0.0123, converged. Right |
   | suspect: NACA 0009, 5.525 million, 19.1° | accepted | **1.635 / 0.0450, converged**; the largest lift of the sweep from 14.1° to 20.1° |
   | refused: NACA 2408, 200,000, 13° | **refused**, no numbers | **2.004 / 0.0119, "ok", converged**, from the older method |
   | refused: NACA 0009, 5.525 million, 21.1° | refused | not converged. Right |

   - The neighbour is **never** passed on: 0 of 28 checked solves in three sweeps.
   - The replacement by the older method is not new; the public version does the same. But it defeats the purpose of this change, and no test covers it.

3. **Downward sweeps now lose right answers that the public version has (line 15437).** Near the stall the caller's neighbour lies at the larger angle and is no longer used for the walks.
   - NACA 4409, 200,000, 12.5° after 13°: the public version gives 1.518 / 0.0650. The second version finds the same 1.518 from rest, then returns the lone solve's 1.412 / 0.0499.
   - NACA 23009, 200,000, 14.25° after 14.75°: 1.183 / 0.0617 becomes 0.927 / 0.1044. Upward sweeps and a single call give 1.183 in this version too.

4. **The test looks one way only (lines 15367 to 15371).** A lift that is too low always passes and becomes the tested neighbour; right answers above it are then refused. This is the cause of the P3 miss at E387, 202,000. Accepted in P7 in this way: NACA 4409, 13.5°, lift 1.107 between 1.508 (13°) and 1.298 (14°). It is on the careful side for the largest lift, but it is a wrong value marked `checked`.

### Misleading statement

5. **README line 150.** "No answer is returned as converged … before its lift and drag follow" is untrue for `solve_coupled_case` and `solve_coupled_polar`, the functions the app uses (finding 2). "A polar pays nothing" holds for upward polars with `solve_coupled_polar_viscal` only. The app's sweep of the NACA 0012 from 0 to 14° needs 51 inner solves against 30. "A few more solves" for a single call is 9 to 14 in place of 2 near the top, and up to 35 past it. The last sentence of the paragraph (compare with the angles around) is right and should stay.
6. **README line 146** says that in a polar the second start is "the point before". Near the stall that is no longer so for downward sweeps (finding 3).
7. **P1 was met by the letter of the rule, with a judge that has a gap** (section 2). REGISTRATION_2 should say so.
8. **P4 is diluted.** Only 219 of the stored answers lie 0.05 or more past the top, the region this change is about. Six lost there is about 3 in 100, not 3 in 1,000. The 58 stored answers of the DU 91-W2-250 were not repeated, and REGISTRATION_2 does not say so.

### Small

9. The neighbour's mark is trusted without comparing Mach number, equations and forced transition (lines 15392 and 15393). Found by reading; I ran no case.
10. The tests check the limits and the filling of gaps. None covers the lone solve, a sweep, or the app's two functions.
11. Loops: all are bounded, none is endless. But a refused angle is dear: up to 414 s in P7 and 454 s for one checked solve in the app's route. The whole app call took 717 and 814 s.

## 4. The questions of the task

**What a user gains.** The worst known false answers are gone. The public version still returns lift 2.030 (NACA 0009, 6 million, 19°), 1.860 and 1.838 (E387, 203,800 at 13° and 203,000 at 12.75°) as converged.

**What a user loses.** 6 of 2,224 answers on stored polars, and the two right answers of P3. Near the stall of the two scan sections the second version also refuses about 7 in 100 of what the first version of the cure accepted (33 of 451); I did not count that against the public version.

**On other sections the gain is not visible.** On 12 of my tasks solved with both versions (106 solves): the same one false answer in both; 49 equal, 45 refused by both, 6 gained (5 by the lone solve), 3 lost, 3 changed (two for the worse, finding 3). I chose these tasks where the method is troubled, so they say nothing about ordinary use.

**Would the P3 miss alone forbid merging?** No. Saying "not verified" at a right answer is honest if the README says so. What forbids it is P7, the lone solve and the app's route.

**Time** (an estimate: the machine was busy, two rounds in turn; the number of inner solves does not depend on that).

| | Public, inner solves | Second, inner solves | Seconds, second / public |
|---|---|---|---|
| Five ordinary upward polars | 112 | 112 | 51 / 51 and 41 / 33 |
| Ten single calls at or just before the top | 20 | 118 | 33 / 11 and 27 / 7: three to four times |
| Five fixed lifts at 0.97 of the top | 32 | 90 | 28 / 13 and 21 / 8: two to three times |

The fixed-lift search pays because it often comes from the larger angle, and then the chain from rest is built anew (`operating_modes.jl:155`).

## 5. The change I ask for

1. **No answer on the word of one inner solve.** Past the clear range, accept the lone solve (15464) and the last list (15467) only if a second solve from a different start gives the same lift and drag, with the limits of `same`. Otherwise return "not verified". By the traces this removes the P7 false answer and all four grade 1 points. In P7 the lone solve gave 8 of 269 accepted answers; how many the last list gave I did not record. The author has to measure the price.
2. **Use the caller's neighbour for the walks again** in downward sweeps, and the tested one only for the test.
3. **The app's route:** hand the neighbour on in sweeps, and never report the older method's answer as converged where the checked solve has refused. A test for it: NACA 2408, 200,000, 13°.
4. Correct README lines 146 and 150, and compare Mach number, equations and transition in the mark check.

**Rules it must meet, written down before it is run:**
- **P1 on a fresh grid,** with a judge that has no gap (mine, or bounds set at the largest right value): no grade 1 answer. The grids scan, scan1b and scan2 and all my points have now been read. They are checks, no longer evidence.
- **P7 again,** by a reviewer, on new points: no grade 1 answer. The six cases of section 2 and the NACA 2408 at 10° become named points.
- **P4** with the same limit, and the share lost past the top stated beside it.
- **P6** with the app's sweep included.

REGISTRATION_2 rules out a third change of the same test. Items 1 and 2 leave its limits alone and change which solves may speak; the author should say openly whether that is allowed under this rule. If the lone solve is removed and a fresh scan still holds grade 1 answers, the approach has reached its end.

## 6. Not checked

- P5 and the full test set (neither was run by me), the 9,360 stored pairs behind the limits, and P2.
- Which of two stalled flows is the real one: no tunnel data were used. "False" rests on the shape of the curve and on independent starts.
- Derivatives (`viscal_derivatives`) and lift types 2 and 3: read, not run.
- Right answers held back: 55 of my 255 different points were accepted in no way. Solved once from rest, 42 do not converge, 1 is false, 1 lies on the line of its neighbours and was held back (NACA 64-206, 3 million, 11°), 11 stay open.
- Time on a quiet machine; whether the app's page waits long enough for a refused angle.

**State at the end:** none of my processes is running; the public repository and re2 (ec664cf) are unchanged.

**Verdict: NOT ACCEPTED.**
