# The search for the transition point: no leap into a flow that breaks up

Written 27 December 2026, 13:57 Madrid, before any code. Fault found in D2 (`../laminar_design_20261226/DESIGN_D2.md`, verdict); in `main` since 165f034 and before.

## What happens (from 989 stored runs; `survey_ways.jl`, `survey_steps.jl`, `survey_drag.jl`, run from `validation/`)

- 972 of 989 runs with predicted transition settle. Of the 17 that do not, 9 are the NLF(1)-0416 and its design at Re 4e6, 8 are at Re 2e5 to 1e6.
- After a settled flow the search moves the point to the new reading at once. Moves above 0.010 chord: 11 of 42 runs fail. All smaller ones: 6 of 857.
- Where the lower layer nearly separates the reading leaps by 0.007 to 0.015 chord. Example (final shape, 1.7834°): settled with the point at 0.6381, reading 0.6505, moved there, the flow broke up.
- After a move a run that settles again does so within twice the steps it took to its first move (339 ways back; 98 % within 1.21 times).
- On the way back the drag stays within 2.5 % of the settled one in all but 2 of 121 cases (one 56 %, one 2.8 %); in 6 of 7 failures it leaves it by 38 % or more.
- A second, slower failure: both sides leap in turn (1.7234°), and neither is accepted, because the other side has moved by more than 0.002 meanwhile.

## The change (`transition.jl`, `steady_march.jl`; only what happens AFTER a flow has met its tolerances)

1. **Short first.** The first move after a settled flow is 0.005 chord at most. The limit doubles only while the reading comes nearer; when it recedes the limit goes back to 0.005.
2. **A move can be taken back.** The settled flow is kept. If after a move the drag leaves the settled one by more than 10 %, or the flow has not settled within twice the longest way so far (150 steps at least), the kept flow comes back, the station tried counts as too far, and the search goes on between the two. When they are less than 0.005 chord apart the kept flow is the answer, and the record says that a station was refused.
3. **Two sides.** A leap between two stations less than 0.005 apart is accepted when the other side was within 0.005 as well (0.002 before).

## Rules, written before the runs

- **T1** The eight failing cases at Re 4e6 (seven of the reading of D2, at 1.7234, 1.7528, 1.7628, 1.7834, 1.8134, 1.9091°, 4.3613°, and 4.5525° on the loop's mesh): at least seven end settled, within the wall time they were given.
- **T2** Runs that make no late move give the same drag to the last digit printed (four cases).
- **T3** Twelve settled runs with late moves: drag within 0.3 %, or within 1.5 % where the point rests on a leap; stations within 0.005 chord; steps together at most 1.15 times.
- **T4** The low-Reynolds failures (Re 2e5 to 1e6): none that settles now may fail; how many of the eight are cured is reported, not required.
- **T5** The tests of the transition (`tools/tests/pbcav_transition.jl`) pass, with new ones for each of the three points.
- One of T1 to T3 fails: no merge; the reason is found first.
Cases picked by rule (`cases.jl`; 24 of 585 stored ones), requests written before the first run of the new solver. T4 follows with `tr_runs.jl`.
Expected: T1 eight of eight (0.6), T3 steps about the same (0.6), T4 two or three cured.

## Log

- 14:01, first form of the code, unit tests: a move that was taken back by mistake (flow spoiled once on purpose) ended the search 0.031 chord from the reading, settled and without a word. So one flow taken back is no proof any more: the search tries again with half the move, and only a second failure at or before that place counts as the limit.
- 14:05 to 14:09: after a flow taken back the moves are short again (it had halved its way back from far, 13 failures in one case); a side known to leap may not make its whole move at once. Unit tests of the search: 745 of 745.
- **28 Dec 03:07, first comparison runs read (`read_t.jl v1`, results in `results/v1`; 24 runs): RULE T1 FAILS, no merge.**
  - **T1: 4 of 8 settle, 7 were asked.** Cured: 1.7234, 1.7528, 1.9091 and 4.3613°. Not: 1.7628, 1.7834 and 1.8134° at the reading of D2, 4.5525° on the loop's mesh.
  - The three at 1.76 to 1.81° run out of time on the way back. Their flows settle one after another, each reading 0.01 to 0.017 chord behind its station (0.633, 0.638, 0.648, 0.653, ... chord). Four moves broke the flow and were taken back (three at 1.7628°, one at 1.8134°; drag +10 to +13 %). A stage took 170 to 467 steps to its tolerances, but its drag stood still after 89 to 338. (Corrected 28 Dec after the review: I had written that they "no longer break up" and gave narrower ranges.)
  - 4.5525° never has a settled flow: the moves WHILE THE FLOW FORMS run away (0.6415 to 0.6499 in eight readings), then it breaks up. Another fault, not touched here.
  - **T2: 4 of 4**, drag the same to nine digits. **T3: 11 of 12**; steps together 0.75 times. The twelfth (NLF, 14°, +0.80 %): the upper station lies at 0.010 to 0.012 chord, and both answers are inside the acceptance window of 0.002 chord. Two answers 0.001 chord apart differ there by 0.80 % in drag and 0.14 % in lift. A limit of the search in `main` as well.
- **28 Dec 03:07, second form, point 4: a flow is judged as soon as its loads stand still** (drag and lift within 1e-4 over 20 steps, residuals within 1000 tolerances), not when it meets the tolerances. On the 46 settled flows of the first form (`ready.jl`) the drag was then within 3e-5 of its last value, in half the steps. The last flow still has to meet the tolerances, with its reading taken again there. A flow that breaks up after that judgement goes back as well (four times the steps allowed). Unit tests: search 745 of 745, march 9 of 9 (one new).
- **Rules for its runs, written before them:** T1 to T3 as above, all 24 cases again. One reservation, made after seeing the twelfth case of T3 and so no evidence for anything: a case beyond 0.3 % whose old and new stations both lie within 0.002 chord of their readings is listed as "inside the window", not as a failure. Expected: T1 seven of eight (0.6), 4.5525° not.
- **28 Dec 03:41, independent review of the second form (scripts in `review_1_study`), before any of its runs. Five findings, all fixed (third form, `search_v3.patch`):**
  1. The step limit counted to the standstill and had become too tight (1.7834° would have been taken back at 244 of 259 steps). Now 400 steps or three times the longest way (`SteadyOptions.tr_way`), twice that after the judgement.
  2. When both sides had moved and the flow broke up, both were blamed, and the innocent side could end 0.03 chord from its reading. Now neither counts, and from there on one side moves at a time (`Transition.single`).
  3. The 20 tries were used up without a word when a reading keeps its distance. Now moves double after three settled ones in a row, and a search that ends by its tries says so (`spent`).
  4. A refused station was only in the record. Now also in the printed line and in the app's note ("No steady flow was found with the point of the ... side nearer to where the pressure asks for it").
  5. A refusal of the pressure solver after a move now brings the settled flow back as well.
  Tests: solver 1098 of 1098 (three more ways to lose a flow, 81 two-sided searches), app 43 of 43. The runs of the second form never started; `chain4.sh` will run the third. The rules stay.
- **28 Dec 04:08, second look by the same reviewer (scripts in `review_2`): all five findings closed, nothing against the runs.** In 40,000 random pairs of independent sides no wrong end. Two repairs since: the test of the step limit did not reach it (the drag rule acted first; now it does, at step 445), and the app's note for a search that ran out of tries has its own words. Known and left: when the two sides depend strongly on each other the search can still end early, always marked refused (2,487 of 20,000 modelled cases, 6,015 in the second form); no test guards the way back after a refusal of the pressure solver, nor the reset of `same` at the first settled flow (the reviewer's `march_mg.jl` shows the former works). Tests: march 15 of 15, app 44 of 44.
- **2026-12-28 05:36:43, third form, three of T1's eight read (`results/runs`): RULE T1 FAILS again.** 1.7234° is cured (479 steps; the old search did not settle in 1,406). 4.5525° is not, as expected. 1.7834° is not either: the lower point has walked from 0.634 to 0.670 in nine moves of 0.005 to 0.010 while its reading went ahead of it, 0.683 at the end; every flow on the way settled, each after 100 to 200 steps, so 500 s are not enough. No fault of the moves: it is a laminar bubble that grows with the point, and the search cannot know how far the reading will run. No merge by the rules. The rest of T1 to T3 is put off (the batch that was running goes on): the stall comes first. When it is taken up again: steps by the slope of the readings from settled flows from the second move on (they are free of noise), and what the solver should do when a bubble has no steady end.
- 2026-12-28 06:17:03: 1.8134° read as well (the batch was already running): INCOMPLETE after 1,166 steps, the same walk of the lower point. T1: one of four cured, five more would be needed of the four left. Third form void for a merge.
