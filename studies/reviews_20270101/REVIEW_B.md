# Review B: controls, slats and slotted flaps against wind tunnels

Written 2027-01-01 11:42 Madrid time (`date`). Reviewer letter B, independent of the author.
Judged: `validation/high_lift_20261228` (called HL here), the log `memory/project_docs/2026-12-28_HIGH_LIFT_PLAN.md` (called LOG, as at private commit 5a1084a4), its public copy `PUB/studies/high_lift_20261228/PLAN.md`, and `PUB/apps/airfoil_web/README.md` (public main 73f5227).

**Verdict: ACCEPT WITH CHANGES.** The numbers are right: every figure I compared is reproduced, and no unsettled run is used as a result. The 2-degree axis correction is right. What has to change is the wording of some conclusions, above all the closing entry on the GA(W)-1 with aileron, the README paragraph on controls, and the statements about three references.

## 1. What I did
- Read every stored run with my own readers (`B/runs.jl`, `B/compare.jl`; printed output beside them) and compared with the tunnel tables. Largest lift = highest settled point, or the top of a parabola through it and its two settled neighbours.
- Opened the source reports and read the figures again on my own page images (`B/pages`, private, not to be published).
- Measured the angle axis of NASA CR-2443 Figure 10 in pixels (`B/axis10.jl`).
- Placed the parts of Boeing's section from the tables with my own code (`B/boeing_gaps.jl`), and measured how far the computed walls of 30P-30N stand from the published outline (`B/geom.jl`).
- Read the private git history to see whether limits came before data. Nothing outside my folder was changed, no flow was computed, the graphics card was not used.

Words: "plain" = the turbulence model as the app uses it by default (SST). "With correction" = the published stall correction, off by default. "Settled" = the run ended STEADY.

## 2. Claims checked

| Claim of the author | Author | Mine | Verdict |
|---|---|---|---|
| GA(W)-1 with correction, largest lift against Wichita at -20, -10, 0, +10, +20 | -15.8, -7.3, -7.0, -5.5, -5.8 % | the same | reproduced |
| Change of the largest lift by the aileron | -0.544, -0.232, +0.214, +0.364 | the same | reproduced (at -20 the top was not reached) |
| GW5, lift at -11.8 degrees (HANDOVER.md line 83) | -0.806, -1.409 | the same, +7.8 to 8.4 % and +9.7 % | reproduced, MISSED; not in LOG |
| CR-2443 Figure 10: labels 2 degrees off | corrected | confirmed three ways (section 4) | reproduced |
| 29 % flap, 35, 40, 60 degrees, corrected angles | largest +0.3, +1.7, +2.1 % | the same (+0.4, +1.7, +2.3 with a parabola) | reproduced |
| 30 % flap, gaps 2, 3, 5 % | largest +4.0, +3.4, +3.8 % | the same; at 2 and 5 % the last angle run, so lower bounds | reproduced |
| Slat: E, F, D largest lift | +10.2, +9.0, at least +20.7 % | the same | reproduced |
| Slat's gain | +0.62 and +0.44 (tunnel +0.45, +0.29) | +0.619, +0.445 (0.451, 0.293) | reproduced |
| 30P-30N, table of LOG lines 234 to 243 | 24 differences | the 18 I recomputed agree | reproduced |
| 30P-30N, finer mesh | +0.3 % at 6 and 21 degrees | the same | reproduced |
| 65(2)-415, rough and smooth, plain and with correction | see table | the same | reproduced |
| NACA 0009 | see table | the same | reproduced |
| README: gain too high by 13 % at 20 and 47 % at 10 degrees | 13, 47 % | 13.0, 47.8 % (47 % from the highest points) | reproduced |
| Boeing model C: part tables, layouts, lift table, pressures | see section 5 | agree with the report | reproduced |

## 3. The clean table
"Lower bound": the highest settled angle is also the last settled one, so the true top may be higher. Lift at a given angle and further rows: `B/compare.out`.

| Case | Quantity | Tunnel | Ours | Difference | Settled |
|---|---|---|---|---|---|
| GA(W)-1, aileron -20, correction | largest lift | 1.053 at 18.3 | 0.887 at 18 | -15.8 % | yes, lower bound |
| aileron -10, correction | largest lift | 1.293 at 16.1 | 1.199 at 15.6 | -7.3 % | yes |
| aileron 0, correction | largest lift | 1.538 at 16.2 | 1.431 at 14.0 | -7.0 % | yes, but 16 degrees is not |
| aileron +10, correction | largest lift | 1.740 at 16.3 | 1.645 at 13.4 | -5.5 % | yes |
| aileron +20, correction | largest lift | 1.906 at 14.2 | 1.795 at 11.9 | -5.8 % | yes |
| aileron 0, **plain (default)** | largest lift | 1.538 at 16.2 | 1.748 at 18 | at least +13.7 % | yes, lower bound |
| aileron +20, **plain (default)** | largest lift | 1.906 at 14.2 | 2.069 at 15.4 | +8.6 % | yes |
| aileron +20, **plain (default)** | change of largest lift | +0.368 | at most +0.321 | -13 % or lower | neutral still rising |
| aileron 0, correction | lift at -11.8 | -0.748 | -0.806 | +7.8 % | yes |
| aileron -20, correction | lift at -11.8 | -1.284 | -1.409 | +9.7 % | yes |
| aileron 0, correction, NASA's tunnel | largest lift | 1.593 at 16 | 1.431 at 14.0 | -10.2 % (-8.3 % with 2 % wall correction) | as above |
| 29 % flap 35 | at 0 / largest | 2.617 / 3.656 at 10.2 | 2.462 / 3.670 at 11.4 | -5.9 / +0.4 % | yes |
| 29 % flap 40 | at 0 / largest | 2.838 / 3.648 at 10.2 | 2.495 / 3.711 at 10.0 | -12.1 / +1.7 % | yes |
| 29 % flap 40, finer mesh | at 0 / largest | the same | 2.506 / 3.710 at 10.1 | -11.7 / +1.7 % | yes |
| 29 % flap 50 | at 0 / largest | 2.776 / 3.656 at 7.7 | 2.441 / 3.407 at 9 | -12.1 / -6.8 % | yes, lower bound |
| 29 % flap 60 | at 0 / largest | 2.927 / 3.335 at 5.2 | 2.782 / 3.413 at 5.4 | -4.9 / +2.3 % | yes |
| 30 % flap 35, gap 2 % | at 0.1 / largest | 2.781 / 3.564 at 10.4 | 2.836 / 3.706 at 10.4 | +2.0 / +4.0 % | yes, lower bound |
| 30 % flap 35, gap 3 % | at 0.1 / largest | 2.775 / 3.702 at 10.4 | 2.706 / 3.827 at 10.6 | -2.5 / +3.4 % | yes |
| 30 % flap 35, gap 3 % | after the top, 12.7 | 2.62 | 3.616 | +38 % | yes |
| 30 % flap 35, gap 5 % | at 0.1 / largest | 2.407 / 3.384 at 10.4 | 2.426 / 3.513 at 10.4 | +0.8 / +3.8 % | yes, lower bound |
| Flap 30, no slat (B4), Re 0.62e6 | at 0 / largest | 2.140 / 3.136 at 10.0 | 2.182 / 3.335 at 10.7 | +2.0 / +6.3 % | yes |
| Flap 40, no slat (C1) | at 4 / largest | 2.858 / 3.080 at 8.0 | 3.060 / 3.232 at 6.9 | +7.1 / +4.9 % | yes, but 5 and 6 degrees are not |
| Slat and flap 30 (E) | at 0 / largest | 2.046 / 3.587 at 15.2 | 2.196 / 3.954 at 17 | +7.3 / +10.2 % | yes, lower bound |
| Slat and flap 40 (F) | at 8 / largest | 3.260 / 3.373 at 11.9 | 3.560 / 3.677 at 11.7 | +9.2 / +9.0 % | yes |
| Slat alone (D) | largest lift | 1.965 at 19.6 | 2.373 at 22 | at least +20.7 % | yes, lower bound |
| 30P-30N, tunnel (TM-112858) | at 6 / largest | 2.870 / 4.170 at 21.3 | 2.833 / 4.094 at 21.4 | -1.3 / -1.8 % | yes |
| 30P-30N, other entry, same tunnel | at 6 / largest | 2.985 / 4.340 at 20 to 22 | the same | -5.1 / -5.7 % | yes |
| 30P-30N, CFL3D computed by others | at 6 / largest | 3.140 / 4.210 at 23 | the same | -9.8 / -2.8 % | yes |
| 65(2)-415 rough, flap 0 / 10 / 20, plain | largest lift | 1.24 / 1.39 / 1.59 | 1.587 / 1.808 / 1.982 | +28.0 / +30.1 / +24.7 % | yes |
| the same, correction | largest lift | the same | 1.345 / 1.573 / 1.772 | +8.5 / +13.1 / +11.5 % | yes (10 degrees unsettled at flap 10) |
| 65(2)-415 rough, gain at 10 / 20, plain | change of largest lift | 0.15 / 0.35 | 0.222 / 0.396 | +48 / +13 % | yes |
| the same, correction | change of largest lift | the same | 0.227 / 0.427 | +51 / +22 % | yes |
| 65(2)-415 smooth, flap 0 / 10 / 15, plain | largest lift | 1.40 / 1.57 / 1.67 | 1.602 / 1.813 / 1.936 | at least +14.4 / +15.4 / +15.9 % | yes, lower bounds |
| the same, correction | largest lift | the same | 1.392 / 1.621 / 1.724 | -0.6 / +3.2 / +3.2 % | yes |
| NACA 0009, control 0 / 20, plain | largest lift | 0.92 / 1.25 | 1.364 / 1.764 | at least +48 / +41 % | yes, 0 is a lower bound |
| NACA 0009, control 0 / 20, correction | largest lift | 0.92 / 1.25 | 1.164 / 1.574 | +26.6 / +25.9 % | yes; the next angle is not |
| NACA 0009, control 30, plain | lift at 0 | 0.84 | 1.002 | +19.3 % | yes; no largest lift |

## 4. The 2-degree correction of CR-2443 Figure 10: RIGHT
Three checks that do not use our results:
1. **The drawing.** At 300 dots an inch the heavy vertical axis line is at pixel column 1273, the label "0" at 1391; one heavy grid division is 117.5 columns = 2 degrees. The labels stand exactly one division to the right of the axis.
2. **The test schedule.** Measured from the axis line, the 40-degree points stand at -9.96, -7.39, -4.90, -2.27, 0.29, 2.78, 5.23, 7.75, 10.4, 12.9: steps of 2.5 degrees with a small wall correction that grows with lift. As printed they would be off by half a degree or more even at low lift, which no wall correction does.
3. **Other figures of the same report.** Figures 7, 13 and 16 have the same schedule (-2.4, 0.1, 2.7, 5.2, 7.7, 10.3, 12.8, 15.2). Figure 7, same model at 40 degrees with another slot, gives 2.53, 2.87, 3.15, 3.37 at -2.4, -0.2, 2.6, 5.1; Figure 10 corrected gives 2.54, 2.87, 3.16, 3.40 there.

Effect: at 40 degrees the difference at 0 is -12.1 % instead of -18.2 %. The largest lift does not depend on it, its angle does. The entry is dated, the old table is kept, and the withdrawn conclusion is named (LOG line 139 on). S2-1 stays missed after it. The reference angle of S2-2 moved from 8.3 to 10.2 with it; that is a consequence, and disclosed.

## 5. Boeing's three-gap case, data only (its runs were not judged)
- `parts.csv`: every number agrees with Tables 1, 2, 4 and 5. `layouts.csv`: all four rows agree with Table 10 and the legends of Figures A11a and A12a.
- My own placing of the parts gives the printed gaps within 0.0004 (one 0.0008) and the first overlap within 0.001. The second overlap agrees only when measured along the vane, which is how the report's Figure 1 draws it; the author did that.
- `measured_lift.csv`: all four curves agree with mine within 0.02. `measured_cp_c44_a00.csv`: agrees with my reading of Figure C13a within about 0.05. The printed lifts quoted from C13a, C14a and C14c, and two of the three from C14b, are right (the third, at 0 degrees, was outside my crop).
- Table A2 (vane 2.5, flap 6.6 % of the wing's chord, at 49 degrees) is quoted rightly.

## 6. Were limits written before data, runs left out, limits moved?
- **Before the data, shown by git:** S2-5 to S2-9, S3-1 to S3-7, CP5 to CP7, SN5 to SN8, GW1 to GW6, S4-1 to S4-6, SA-3. For the rules I looked up, the text today is the text first stored.
- **Not shown by git: S2-1 to S2-4.** They first appear in commit 70e21b7f (29 December 01:44:21), which also holds the first settled result (18 % low). Only the time written in the text speaks for them. CP1 to CP4 likewise first appear together with a first point of an older mesh.
- **Limits moved after data:** one, the time limit in GW6 (900 s, then 1800, then 5400). Disclosed in LOG lines 545 to 547; the outcome was never stated (finding 1).
- **Runs left out:** none in the folders I read that changes a conclusion. Refused and unsettled runs are named in LOG.
- **Unsettled runs used as results:** none found.

## 7. Findings, the most serious first

**1. The closing entry on GA(W)-1 with aileron is more favourable than its own rules (misleading statement).** LOG lines 567 to 571 and 559, and the public copy.
- It says "the study is complete" and gives GW1 and GW2 only. **GW5 was missed at both settings** (lift at -11.8 degrees 7.8 and 9.7 % too strong, limit 7 %). That stands only in HANDOVER.md line 83, so the public log does not say it.
- GW3 and GW4 were met; the entry does not say that either. GW6 as written (900 s) is missed at +10 (2 degrees took 1493 s), at -10 (10 degrees took 1667 s) and at -20. At neutral, 12 and 14 degrees settled in 693 and 729 s in the repeat.
- The sweeps without the correction were registered too, and their tops are not read anywhere in LOG: at least +13.7 % at neutral, +8.6 % at 20 down, and the gain too SMALL (at most 0.321 against 0.368).
- So "a control's gain in largest lift can be used on this section, the level is 6 to 7 % on the safe side" holds only with the correction, which is off by default, and only for upward lift. With the app's default the level is on the unsafe side. Downward lift at -11.8 degrees is too strong even with the correction. At 20 up the level is 15.8 % low, not 6 to 7.
- "GW1 met at neutral" rests on 0.04 %: -6.96 % against a limit of 7 %. The tunnel is read to about 0.02 (1.3 %), 16 degrees does not settle, and two settled runs at 12 degrees differ by 0.5 % (1.3837 and 1.3773), which LOG gives but does not remark on. "Cannot be decided" would be the right word.

**2. README, paragraph on controls: lines 253 to 259 (misleading statement).** The numbers are right, the picture is not complete.
- "Beyond about 15 degrees ... the computed largest lift was then about a quarter or more too high" reads as if large angles caused the excess. It is as large with no deflection: +28 % on 65(2)-415 and at least +48 % on NACA 0009, and +30 % at 10 degrees.
- The third section is missing. There the default is 8.6 % too high at 20 down, and the gain is too small, not too high. So the sign of the error in the gain is not known beforehand, which a user should be told.
- The README claims nothing on slats or slotted flaps. That is right for now.

**3. The two GA(W)-1 tunnels are not like for like, and the log does not say so (misleading statement).** LOG lines 526 to 528; `HL/cases/gaw1_aileron20/SOURCE.md` line 7.
- NASA TN D-7428 states that its wall corrections, about 2 % of the coefficients, "have not been applied". Wichita's aileron report (CR-2833) is silent on lift, but its sister report from the same tunnel (CR-2443) applies "the usual wind tunnel boundary corrections", and the plotted angles (0.13, 4.17, 8.20, 12.17) show the shift such a correction makes.
- Strips: No. 80 grit at 8 % of the chord (NASA), at 5 % (Wichita). Lift: from pressures at mid-span (NASA), from a balance (Wichita). Reynolds numbers 2.0 and 2.2 million are close enough.
- With 2 % taken off, NASA's top is 1.56 and the gap between the tunnels shrinks from 0.055 to about 0.02 there, and to about 0.09 at 8 degrees. "No error of the solver is shown there" stays possible for low angles. But against NASA our corrected top is 10.2 % low (8.3 % after the wall correction), which would miss GW1; the closing entry should say it.

**4. 30P-30N: the second program is not NASA's calculation, and eleven others on file are not mentioned (misleading statement).** LOG lines 206 and 249; `HL/cases/30p30n/SOURCE.md` line 5.
- The CFL3D values were computed by the authors of arXiv 2402.17332 with NASA's program. Write "CFL3D, run by others".
- TM-112858, the tunnel report itself, shows eleven calculations in Figure 2(b). Ours lies below ten of the eleven at 8 degrees (about 3.07 against 3.13 to 3.33) and below all at 16 and 21 degrees. Together with S3-6 (missed, 8 to 10 % low at 0 to 10 degrees) this says: our flap's flow leaves early, as on the 29 % flap at 40 degrees. The close agreement with one tunnel entry (within 2 %) may be two errors that cancel.
- LOG says this result "speaks against a fault of the program" for the slat excess at low Reynolds number. That is too strong while the low miss is unexplained.
- "Two tunnel entries" are two tests in the same tunnel; they differ by 0.1 to 0.2.

**5. Slotted flaps: "largest lift within 4 %" must be quoted with the stall behind it (small; LOG says it, short summaries do not).** At 12.7 degrees on the 3 % slot the tunnel has lost 29 %, ours 5.5 %, so ours is 38 % too high there. The tunnel's points are 2.5 degrees apart, so its own largest lift is a lower bound too. At 50 degrees ours is 6.8 % low at the last angle run.

**6. Boeing, `HL/cases/boeing_c/SOURCE.md` line 6, "corrected for the walls" (small now, but settle it before the runs are judged).**
- The report lists one more correction, the angle induced by the side-wall layers, as considered and NOT applied (volume 2, printed page 9). It gives about 0.6 degrees with blowing, and the model of that example (its Figure 9) is this very section at the 44-degree setting. At the measured slope (0.11 per degree) that is about 0.07 in lift, 2 %. True two-dimensional lift would be higher than the table, so a deficit of ours would be larger.
- The top of setting 12 is 3.90 in the lift figure and 3.989 in the pressure figure. That changes the first step of rule S4-3 from 0.62 to 0.53, with a limit of 0.15. Say which one counts before the run is read.

**7. Lockheed tests (small).** NASA CR-166018 does not say whether wall corrections were applied; `HL/cases/gaw1_slat15/SOURCE.md` should say that this is unknown. Layout F's tunnel point near -0.4 degrees (2.70) is out of line with its neighbours. It is read rightly, but "-8.1 % at 0" hangs on it; on a line between its neighbours the difference is -4.8 %.

**8. 30P-30N outline, the open item of LOG line 563: no fault, can be closed.** The noses were not cut. The largest distance between the published points and the computed wall is 0.0033 chord, at the inner corner of the main element's hollow, which is what the stated rounding radius of 0.008 gives in a square corner. Next is 0.0018, at the slat's lower lip and the hollow's corner, both rounded on purpose. Everywhere else it is under 0.0007.

## 8. Changes asked for
1. LOG and public copy: add GW3 to GW6 with GW5 and GW6 as missed, read the two sweeps without the correction, limit the "safe side" sentence to the correction and to upward lift, and call GW1 at neutral undecided.
2. README lines 253 to 259: say that the excess is there without a deflection too, add the third section, and say that the gain can err either way.
3. State that NASA's GA(W)-1 data carry no wall correction, and give our difference from them.
4. Name the source of the CFL3D values rightly and add the eleven calculations of TM-112858.
5. Findings 5 to 7: one sentence each in the files named. Finding 8: close the item.

## 9. Not checked
- The Boeing runs, the SA-model series beyond reading their log lines, and the hinge-moment figures.
- Whether the meshes are good enough, except the two finer-mesh pairs named above. The aileron sweeps have no finer mesh that I found.
- Pressures on GA(W)-1 with slat and on 30P-30N; the slat's turn of 15 degrees (its derivation from Figure 1 of the report was not repeated).
- 30P-30N tunnel values between the points (straight lines, as the author did); drag and moments of any case.
- NACA Report 824, quoted in LOG line 187 as the second source on NACA 0009.

**Verdict in one line: ACCEPT WITH CHANGES.**
