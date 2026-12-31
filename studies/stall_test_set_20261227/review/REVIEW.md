# Independent review of the stall test set (rule L5), 28 December 2026, 13:35 Madrid
Read from the stored data with my own script (`review/check.jl`, run 13:34). No solver was run. The Fine mesh check had no results yet (`results/fine` empty).

## Verdicts
| setting | L2 | L3 | may it become the default today? |
|---|---|---|---|
| plain | the reference | the reference: +8.9 to +22.0 %, too high in all six cases; the NACA 0012 figure (+11.4 %) is a lower bound | stays (L4) |
| griffin (published) | met | **met as written**, with either value for case 3. The 10 % clause with the other tunnel is **undecided in substance**: 9.94 %, closer to the limit than the scatter | **no**: L5 is open, and see MUST 1 to 6 |
| m2900 (0.29) | met on five cases | **not met**: in cases 1 and 3 an unsettled run is higher than its settled top; case 7 cannot repair that | no |

Published correction, largest lift against the measured one: case 1 -4.7, case 3 -0.9 (-9.9 against 1.672), case 4 +4.7, case 5 -2.6, case 6 -1.6, case 7 -7.4 %. Mean 3.65 % against plain's 15.07 (other tunnel 5.16 against 13.23; two thirds allowed). 0.29 without case 7: mean 5.8 %, worst +9.7 % (+10.5 % against the lowest of Ladson's three grits).

## 1. The readings, done again
**Runs.** 201 angles asked, 180 stored, 172 settled, 8 not, 21 never run or without a start. Every stored run has the right section (wall faces within 4.4e-5 chord of the section file), Reynolds number, N or given stations, and model. Every counted run meets 1e-6 and 1e-7 at the end of its history; its lift moves by less than 1e-6 over the last ten steps; the lift I integrate from the wall file agrees within 7e-5. The friction of the laminar part asks for the right Reynolds number in all six cases (5 to 11 % low, the same way each time). No unsettled try in the logs, first tries included, is above a counted top except the two of 0.29.
**Differences from `score.jl`; none changes a verdict.**
- Measured tops from the points themselves: case 4 1.6227 (it has 1.62), case 7 1.4241 (1.423), case 1 1.7665 (1.767).
- L2: published 2.9 % (it has 2.4), plain 3.9 % (3.7). It drops 4 and 6° of case 3 without saying so, because the measured points are 5.8° apart there.
- `measured.csv` of the correction study holds a false point, `nlf0416,free,9.852,0.4194`: the legend's mark in the figure it was read from. It spoils the printed "measured 10:1.083", not L2.
- It does not list the angles that never ran, and counts the unfinished case 7 of 0.29 (-18.9 %) in its mean.
- L2 is a mean over cases. Case by case the published correction is 1.7 points worse than plain on the S805 (4.0 against 2.2 %).

**Not as the plan says:** five counted runs rest on a transition point 0.013 to 0.18 chord from its reading (63(3)-618 plain 10°, S814 plain 11 and 15° and published 17°, S805 published 11°). The search accepts a leaping reading; Amendment 2 says the points agree. None is a top of the published correction or enters L2.

## 2. The measured values
- **Confirmed at the source:** case 1 (TP-1861 figs. 11(d), 13: 1.77; wall-corrected), case 3 (TR 824 p. 141: 1.52 at Re 3e6), case 5 (SR-440-6919 p. 8: 1.32, wall-corrected), case 6 (SR-440-6917 p. 10: "approximately 1.18", fig. 15(c) 1.185, wall-corrected), case 7 (Alber, table 5: 1.42, blockage-corrected).
- **Case 4 could not be checked:** the copy of TM 4074 on disk is cut off (2.0 of 11.3 MB). The value is plausible: McCroskey's figure 13 shows about 1.59 to 1.66 without grit at Re 6e6.
- **Case 7 may be read too harshly and too kindly at once.** Harshly: NACA's own tunnel gives only about 1.40 at twice the Reynolds number (TR 824 p. 173). Kindly: Alber's tunnel has up to 0.3 % turbulence and their own calculations use N = 5, ours N = 9; earlier transition lowers the lift.
- **Case 3, the second tunnel, follows the rule's letter but is not like for like.** 1.672 is 1.1 times NACA's value, not a measurement. Coles and Wadcock's lift is 1.668 at Re 1.52e6 with both sides tripped. The solver has been run at exactly that point (`../stall_correction_20261227/results/sweep/tmr.csv`): **published 1.366, -18.1 %; 0.29 -8.9 %; plain 1.648, -1.2 %.** Scored that way the published correction fails the 10 % clause. Their report is not on disk, so I cannot say which tunnel is right; but this result was known at 17:27 on 27 December, four hours before the rules, and the table of 28 December does not show it.

## 3. What may mislead
- **Not a blind test on cases 1 and 3.** The published correction's lifts there (1.684, 1.531) were stored by 20:57 on 27 December; L1 to L5 were written at 21:33. Cases 1 and 5 are also in the correction's own paper. On the remaining three (4, 6, 7) the clauses still hold: mean 4.6 against 12.7 %, worst 7.4 %.
- **An earlier rule said no.** The correction study let the default change "only if S0 to S4 hold"; S3 (harmless below the stall) and S4 (Fine mesh) failed and its verdict was "an option, not the default". The new rules replace that without saying so.
- **The 1.7 % at 14° (case 3).** Station 0.01160 reads 0.01222 and gives 1.5057; station 0.01234 reads 0.01166 and gives 1.5311. On a straight line the station equals its reading at 0.01195: lift about 1.518, -0.1 % and -9.2 %. That supports the author's cause but does not prove it, since the two runs also started differently. The clause leaves room for a fall of 0.06 % only.
- **Mesh.** The stored Fine mesh runs of 27 December are 1.1 to 2.1 % below the Standard ones. The same fall here gives -10.9 to -11.8 % for case 3 (other tunnel) and -8.4 to -9.3 % for case 7. **So L5's 2 % can be met while L3 fails on the Fine mesh.**
- **Starts.** Most angles start from the coarser mesh, not from the angle below, and no sweep came down again. Known differences between starts are 0.5 to 0.8 %.
- **Case 1's top is the last angle that settled** (13°); at 14° the lift still wandered between 1.41 and 1.67. The top is not bracketed by a settled angle.
- **After the stall** the published correction is no prediction: NACA 0012 at 18° 1.699 (measured 1.00 to 1.19), 63(3)-618 about 10 % low.
- **Amendments.** The changed set-up of case 4 is the same for all models and was made before any usable run. The repeat on one solver moved no settled lift by more than 0.5 % except the 14° above. I find no choice that favours a model.
- **Leaving out any one case** does not change the published correction's result, with either tunnel.
- **Drag is in no rule.** At 4 to 8° the correction changes lift by -0.5 to -5.6 % and drag by -2.6 to +8.8 %; at 10 to 12° drag by up to +57 %. Against drag I read roughly from the reports' figures it is nearer than plain on case 3 and mostly on case 1, similar on case 6, and clearly too high on the S814 near lift 1.25.

## 4. Before a change of default
1. **MUST** finish the Fine mesh check and, beside the 2 % rule, apply L3 again with the Fine tops. Write down before reading it what follows if case 3 falls below 1.505 (10 % under 1.672).
2. **MUST** put the Coles and Wadcock point (-18 % against plain's -1 %) in the reading, and before the user when the user decides.
3. **MUST** settle case 3 at 14°: both starts at the same station, near 0.01195.
4. **MUST** state that the correction study's rule is being replaced, and that cases 1 and 3 were known when the new rules were written.
5. **MUST** read drag at design lifts against the reports, by a rule written first. The stored runs suffice.
6. **MUST** commit the solver that was tested. `mg1` is uncommitted, in a folder that may be deleted, and its transition search failed its own rule T1. The results hold for that solver only.
7. **SHOULD** state the promise as: Standard mesh, six closed-edge sections, Re 1 to 6 million, largest lift -7 to +5 %, one known point at -18 %, nothing after the stall. Blunt edges (cases 8 and 9) are untested.
8. **SHOULD** run case 7 at N = 5 near its top, find a settled angle past case 1's top, and make one sweep downwards.
9. **SHOULD** correct `score.jl` and `measured.csv` as above, fetch a whole TM 4074, and copy the plain NACA 0012 files at 19 and 20° before `0012_plain_more` overwrites them.
