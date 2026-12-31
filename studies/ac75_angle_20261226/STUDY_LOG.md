# How large a change of angle can the hydrofoil section stand? (26 December 2026)

User, 26 Dec ~09:17: "make this user input and use 0.5 degrees for now". ac75g (iteration 62) stands +0.03° to +0.07° at points 1 to 5 (`../ac75_third_opinion/results/g62_limits.txt`). Before a design run of about 15 h: is ±0.5° possible at all within the present thickness, nose radius, lifts and limits?

## JXfoil cannot judge this section (`jxfoil/`)
At a fixed angle its lift for point 1 depends on the panels and does not converge: 0.448 (160 panels) to 0.517 (320, close at the trailing edge). For NACA 2412 the same change of panels moves it by 0.0004 (`jxfoil/panels.txt`). The section's upper side closes at 21.6° (`jxfoil/edge.jl`; NACA 2412: 11.8°), where the layer separates locally. That explains the open question of 18 and 25 December, why JXfoil needs about 1° more angle at point 1 and reads -0.70 to -0.78 at the nose: its lift is short, by an amount set by the panels. **The Design search page uses JXfoil with 160 panels, so it is pessimistic on such sections.** To do: a check there (repeat with other panels and say so).

## The model used instead (`model.jl`, `calibrate.jl`)
Potential flow with the angle and the lift given. Lift law and one pressure correction per stretch of wall come from the low-speed solver's stored Fine runs of iteration 62. The correction is taken at the required lift only; at the other angles (-0.25° to +0.375°) the model then gives the lowest pressure within 0.0035 of the solver's at all six points. Not known: how the lift law and the corrections change with the shape. That is what the check below is for.

## Scan (`scan.jl`, `again.jl`; results in `results/again_*.txt`)
t = smallest excess of suction over the limit (0.001 kept back) that a shape of the family can reach; t <= 0: possible. The searches are local, so t is an upper bound.

| Change of angle | t |
|---|---:|
| ±0.00° | -0.0214 |
| ±0.10° | -0.0155 |
| ±0.20° | -0.0092 |
| ±0.30° | -0.0021 |
| ±0.35° | +0.0006 |
| ±0.40° | +0.0045 |
| ±0.45° | +0.0055 |
| ±0.50° | +0.0116 |

At ±0.5°:

| Changed | t |
|---|---:|
| lift of point 1 x 0.90 | +0.0006 |
| lifts x 0.95 | +0.0007 |
| without point 1 | -0.0013 |
| radius free | +0.0084 |
| radius x 1.5 | +0.0554 |
| points 3,5,6 | -0.0021 |
| points 1,3 | +0.0086 |
| angle ±0.60° instead | +0.0154 |
| thickness x 0.70 | -0.0141 |
| thickness x 0.85 | -0.0061 |
| thickness x 1.10 | +0.0257 |
| thickness x 1.20 | +0.0705 |
| point 1 alone | -0.0176 |
| point 2 alone | -0.0232 |
| point 3 alone | -0.0042 |
| point 4 alone | -0.0188 |
| point 5 alone | -0.0047 |
| point 6 alone | -0.0210 |

(Started 09:40, `verify.sh`.) **Check in the low-speed solver, rule written before any of its runs is read:** the shapes a30 (±0.30°, present thickness) and a50t (±0.5°, thickness at least 0.85 of the present) at the model's three angles. The model is taken as good enough to steer the design if at points 1, 3, 5 and 6 the lowest pressure is within 0.010 of the model's at the same lift and the lift within 3 %. Otherwise the correction is renewed at the new shape and the scan repeated once from there.

**First two of the twelve runs, read 26 December, 10:25** (`read.jl`, `renew.jl`): point 1 of both shapes.
- Lowest pressure at the same angle and lift: within 0.0023 (a30) and 0.0004 (a50t) of the model's. Met.
- Lift at the model's angle: 6.6 to 7.6 % (a30) and 3.3 to 4.7 % (a50t) below the model's. **Not met (3 % allowed).** The steeper tail loses 0.227 and 0.209 of the lift instead of 0.188. So the correction is renewed at the new shapes, as the rule says, when all points are there.
- The pressure corrections by stretch are nearly the same at the three shapes (0.005, but for the first stretches of the nose). Only the lift law moves.
- What it means at point 1: the required lift needs 0.19° more angle on a50t. Its margins then are about +0.022, and +0.013 half a degree higher (by the three runs' slopes, 0.0176 a degree): better than the model promised (0.0155 and 0.0071).
- Drag at point 1: 0.00939 and 0.00920 (iteration 62: 0.009359), at lifts 0.465 and 0.480 instead of 0.50.

## Eleven of the twelve runs, and the scan repeated with the renewed correction (26 December, 12:27)

Point 2 of a30 is still to come. Tools: `read.jl`, `renew.jl`, `scan2.jl`, `blend.jl`; results in `results/scan2_a50t.txt`, `blend_a50t.txt`, `cross_*.txt`.

**Against the rule:**
- **Lowest pressure on the upper side at the same angle and lift: met.** At most 0.0039 off on a30 and 0.0071 on a50t (points 1, 3, 5, 6: 0.0036).
- **Lower side of the nose at the smallest angle: the solver is milder by 0.026 to 0.048.** The model was cautious there.
- **Lift at the model's angle: not met.** It is 6.6 to 30.5 % low on a30 and 3.3 to 28.8 % on a50t (the large figures are at small lifts; in lift itself 0.02 to 0.04). So the correction is renewed, as the rule says.

**Renewed correction** (from a50t's own three runs per point; the pressure corrections now follow the lift).
- Read on a30 it gives the lowest pressure within 0.0055, always on the cautious side, and the lift 0.008 to 0.016 too high. The other way round: within 0.0027 and 0.0165.
- On iteration 62, further away: within 0.0115 (cautious side) and 0.025 in lift.
- A lift error only moves the angle at which the required lift is met. It hardly moves the margins at that lift.

**The scan again** (t: how far the worst point misses, 0.001 of reserve included; t of 0 or less is possible):

| Tolerated angle | Thickness | Lifts | t |
|---|---|---|---:|
| ±0.30° | present | present | -0.0031 |
| ±0.35° | present | present | +0.0001 |
| ±0.40° | present | present | +0.0032 |
| ±0.40° | x 0.95 | present | -0.0008 |
| ±0.50° | present | present | +0.0095 |
| ±0.50° | x 0.95 | present | +0.0049 |
| ±0.50° | x 0.90 | present | +0.0001 |
| ±0.50° | x 0.88 | present | -0.0021 |
| ±0.50° | x 0.85 | present | -0.0042 |
| ±0.50° | present | x 0.95 | +0.0014 |
| ±0.50° | present | x 0.94 | -0.0001 |
| ±0.60° | x 0.85 | present | +0.0048 |

- **±0.5° is not possible at the present thickness and lifts.** It needs a section about 10 % thinner, or about 6 % less lift at all six points (6 % more area).
- **As the section stands, about ±0.35° is the most.** Each hundredth of pressure is worth about 0.15°, so the correction's 0.005 means about ±0.08°.
- The thickness and nose-radius limits are the present section's own values (the scan's rule), not a strength requirement. What the boat's structure needs is the user's to say.

**Two shapes checked next** (started 12:26, `verify.sh`, `export2.jl`: angles from the renewed model):
- **b50**: ±0.5°, thickness x 0.88. Least margin by the model 0.0031.
- **b35**: ±0.35°, present thickness. Least margin by the model 0.0009.

Rule, written before any of their runs is read: a shape counts as confirmed if, with the solver's own lift line through its three runs, the lowest margin at the required lift and at that angle ± the tolerance is above zero at all six points. If the lift misses the required one by more than 0.01, the point is repeated at the corrected angle before it is judged. Drag at the required lifts is set beside iteration 62's (0.009359, 0.008237, 0.007928, 0.008752, 0.007914, 0.007514).

## b50, point 1: fails; the lift law was the weak spot (26 December, 12:53)

Read by `read2.jl b50 0.5` (the shape's own three runs, parabolas in the angle): required lift at 0.424° (model 0.339°); margins +0.0245, +0.0159 and **-0.0088** at -0.5, 0 and +0.5°. The last is the suction peak on the upper side of the nose (0.012 chord). **By the rule b50 fails.**

- **Pressures: right.** At the same angle and lift the model is within 0.0010 in all three runs.
- **Lift: 0.009 too high in the model**, so the required lift needs 0.085° more, and the nose feels that.
- **I wrote above that a lift error hardly moves the margins at the required lift. That is wrong at the upper end of the angle range**, where the nose peak decides: 0.085° cost 0.012 there. It holds for the margins on the wall further back.

**Cure** (`law.jl`, `scan3.jl`): the lost lift now comes from one law for all shapes and points: a constant, the closing angle of the upper side over the last 3 % and from 0.90 to 0.97, the thickness at 0.90 and the lift. Fitted to all 18 cases: worst miss 0.0039. b50's point 1 is predicted to 0.0021 without itself. So the search now knows what a steep tail costs in angle. The reserve against the limit is 0.005 instead of 0.001, about 0.04° of angle at the nose.

**The scan again** (t of 0 or less is possible, reserve 0.005 included):

| Tolerated angle | Thickness | Lifts | t |
|---|---|---|---:|
| ±0.20° | present | present | -0.0025 |
| ±0.25° | present | present | +0.0002 |
| ±0.30° | present | present | +0.0035 |
| ±0.40° | present | present | +0.0096 |
| ±0.40° | x 0.90 | present | -0.0018 |
| ±0.50° | present | present | +0.0160 |
| ±0.50° | x 0.90 | present | +0.0052 |
| ±0.50° | x 0.85 | present | -0.0002 |
| ±0.50° | present | x 0.92 | +0.0030 |
| ±0.50° | present | x 0.90 | -0.0004 |

So with an honest reserve: **±0.25° at the present thickness and lifts; ±0.5° needs a section 15 % thinner or 10 % less lift.** A free or a larger nose radius does not help (+0.0157, +0.0395).

The queue b50, b35 is stopped after b50's point 3. Checked instead: **c50** (±0.5°, thickness x 0.85) and **c25** (±0.25°, present thickness), `export3.jl`, the same rule. If the lift misses by more than 0.01 the point is repeated.

## 26 December, 13:25: c50, point 1: holds

`read2.jl c50 0.5`: c50 is the section for ±0.5° with 0.85 of the thickness (`s3_a50t_d_050_thickness_x_085.z`). At the required lift 0.50 (0.294°) the lowest margins are +0.0227, +0.0140 and +0.0054 at -0.5, 0 and +0.5°, all on the upper side at 0.76 of the chord; drag 0.009287, 0.77 % below iteration 62. The middle run missed the lift by only 0.0019, so the new lift law holds on a shape it had not seen. The nose peak, which broke b50, no longer decides. The run stood only +0.0054 at the upper end: point 1 was the hardest of the six in the fast model too; the other five are running.

a30 (±0.3°, old scan), all six points: points 1, 3 and 5 fail (-0.0551, -0.0088, -0.0024), points 2, 4 and 6 hold; drag +0.67 to +1.27 %. Outdated by scan3.

**c50, point 3, read 26 December, 13:38: holds.** Required lift 0.19 at -0.724°; lowest margins +0.0177, +0.0111, +0.0046 at -0.5, 0, +0.5° (at the upper end the nose region at 0.13 chord decides); lift missed by 0.0024; drag 0.007827, 1.27 % below iteration 62. b50 stood at +0.0012 here.

**Pictures, 26 December, 13:58** (`picture_c50.sh`, `pictures/`; Airfoil Lab's Standard mesh, point 1, 0.5° above the angle of the required lift): lowest wall pressure coefficient -0.675 on iteration 62 and -0.516 on c50, limit -0.52; lift 0.5542 and 0.5540, drag 0.00924 and 0.00915. Sent by Telegram.
**c50, points 6 and 5, read 26 December, 14:31: both hold.** Point 6 (required lift 0.13 at -0.602°): +0.0203, +0.0449, +0.0051; drag 0.007413 (-1.34 %). Point 5 (0.18 at -0.675°): +0.0273, +0.0208, +0.0055; drag 0.007813 (-1.27 %). At the upper end the nose region decides on both (0.07 and 0.13 chord). Lift missed by 0.0010 and 0.0029. Points 2 and 4 are left.

**The other way to ±0.5°, prepared 26 December, 14:36.** So that the choice between a thinner section and less lift rests on two checked sections, the scan's shape at the present thickness with 0.90 of all required lifts (`s3_a50t_d_050_lifts_x_090.z`, set **l50**) goes through the same check after c50: `export3.jl ... 0.5 0.9`, `verify.sh l50:...`, `read2.jl l50 0.5 0.9`. Same rule. Its drag is not comparable with iteration 62's, which is at the full lifts.

**c50, point 2, read 26 December, 14:44: holds.** Required lift 0.26 at -0.721°: +0.0199, +0.0133, +0.0069, all on the upper side at 0.76 chord; drag 0.008176 (-0.73 %); lift missed by 0.0020. Only point 4 is left.


**c50 as one curve, 26 December, 14:56** (`spline_points.jl`, `../ks_paper_20261114/stage21_design/spline_define.jl`, `spline_check.jl`, `export_curve.jl`; files in `spline/`). The scan's shape without its flap angles is fitted in the geometry form of all our solvers. At the standard tolerance of 1e-5 chord: degree 4, 75 control points, largest distance 9.80e-6, 7 extremes of the curvature along the whole outline (4 between 0.1 and 0.95 chord), nose radius 0.00467 (the points: 0.00435). In the fast model the margins, with the reserve of 0.005 taken off, change by at most 0.0013:

| Point | -0.5° | required lift | +0.5° |
|---|---|---|---|
| 1 | +0.0186 -> +0.0179 | +0.0100 -> +0.0090 | +0.0011 -> -0.0000 |
| 2 | +0.0152 -> +0.0152 | +0.0086 -> +0.0085 | +0.0015 -> +0.0015 |
| 3 | +0.0131 -> +0.0124 | +0.0073 -> +0.0064 | +0.0009 -> +0.0002 |
| 4 | +0.0254 -> +0.0260 | +0.0188 -> +0.0194 | +0.0119 -> +0.0126 |
| 5 | +0.0224 -> +0.0212 | +0.0159 -> +0.0152 | +0.0018 -> +0.0005 |
| 6 | +0.0158 -> +0.0149 | +0.0402 -> +0.0393 | +0.0009 -> +0.0003 |

A first fit at 2e-5 (`spline/tol2e5/`) cost up to 0.0064 at point 3 and is not used. The curve is the shape that would be built, so its three hardest points (1, 3, 6; set **c50s**) go through the detailed solver after c25 and l50 (`wait_c50s.sh`), read with `read2.jl c50s 0.5`, same rule.

**c50, point 4, read 26 December, 15:03: holds, and with it all six.** Required lift 0.37 at -0.257°: +0.0296, +0.0230, +0.0167, all on the upper side at 0.76 chord; drag 0.008700 (-0.60 %); lift missed by 0.0001.

## 26 December, 15:03: ±0.5° is confirmed for c50

Lowest margins at the required lift, in Airfoil Lab's low-speed solver (Fine mesh, turbulent from 0.01 chord):

| Point | Required lift | -0.5° | 0 | +0.5° | Drag against iteration 62 |
|---|---|---|---|---|---|
| 1 | 0.50 | +0.0227 | +0.0140 | +0.0054 | -0.77 % |
| 2 | 0.26 | +0.0199 | +0.0133 | +0.0069 | -0.73 % |
| 3 | 0.19 | +0.0177 | +0.0111 | +0.0046 | -1.27 % |
| 4 | 0.37 | +0.0296 | +0.0230 | +0.0167 | -0.60 % |
| 5 | 0.18 | +0.0273 | +0.0208 | +0.0055 | -1.27 % |
| 6 | 0.13 | +0.0203 | +0.0449 | +0.0051 | -1.34 % |

What it rests on: a steady, fully turbulent flow; an angle that changes slowly; the largest thickness goes from 10.0 to 8.85 %. The smallest margin is 0.0046 (point 3), of the size of the fast model's worst miss (0.0044). Still to come: the same shape as one exact curve (c50s), ±0.25° at the present thickness (c25), ±0.5° at the present thickness with 0.90 of the lifts (l50).

**l50, point 1, read 26 December, 15:12: FAILS, narrowly** (`read2.jl l50 0.5 0.9`). Required lift 0.45 at 0.575°: +0.0312, +0.0223, -0.0027; at +0.5° the nose at 0.012 chord decides. The middle run missed the lift by 0.0081 (fast model: 0.498°), inside the 0.01 that the rule allows, so the point is not repeated: the model's lift law is less exact for this shape than for c50 (0.0019), and the 0.08° it costs are what is missing at the nose. So ±0.5° at the present thickness needs somewhat more than 10 % less lift, or a shape with the nose relieved. The other five points go on, to see where else it stands.

**c25, point 1, read 26 December, 15:23: FAILS** (`read2.jl c25 0.25`). Required lift 0.50 at 0.826°: +0.0189, +0.0148, -0.0043; at +0.25° the nose at 0.012 chord decides. The lift is missed by 0.0070 (fast model: 0.760°), drag 0.009588, +2.45 % against iteration 62.
So both shapes at the present thickness (c25, l50) miss at point 1 for the same reason: the solver needs 0.07 to 0.08° more angle for the lift than the model's law says, and the nose has no room for it; on c50 the law held within 0.02°. The statement "±0.25° at the present thickness" is therefore NOT confirmed. When all twelve points are in: fit the law again with these runs, scan again at the present thickness, and check the new shape. Until then the honest figure is: less than ±0.25° at the present thickness and lifts.

**The lift law fitted again, 26 December, 15:30** (`law2.jl`, `law3.jl`, `scan4.jl`; 28 shape-and-point cases, now with c50, c25 and l50). No other choice of tail measures does better than the present one (closing angles over the last 3 % and from 0.90 to 0.97, thickness at 0.90, lift): predicted without the shape itself, point 1 of c25 and l50 comes out 0.0050 and 0.0063 of lift too low, that is 0.05 to 0.06°. The cause is a difference between the thick and the thin family that the law does not hold. Hung up at one shape's own runs, point by point, the same law foretells unseen shapes *of the same thickness* within 0.0018 (thin family from c50: a50t at six points, b50 at two) and 0.0014 (thick family from c25: a30 and l50 at point 1); in angle at most 0.016° and 0.025°. Across the two families it stays at 0.01. So `scan4.jl` searches each family from its own anchor: c50 for the thinner shapes; for the present thickness c25 at point 1 and a30 at the other five, until c25's other points are in (then again).
Searched now: (1) at the present thickness, which tolerance or how much less lift is really possible; (2) the smallest cut in thickness that still gives ±0.5°. Reserve against the limit unchanged, 0.005.

**l50, point 3, read 15:30: holds** (`read2.jl l50 0.5 0.9`). Required lift 0.171 at -0.468° (model -0.480°, lift missed by 0.0013): +0.0186, +0.0123, +0.0054; drag 0.008018.

**c25, point 3, read 15:39: holds** (`read2.jl c25 0.25`). Required lift 0.19 at -0.237° (model -0.241°, lift missed by 0.0005): +0.0121, +0.0091, +0.0051; drag 0.008034 (+1.34 %). The section as a whole stays failed because of point 1.

**Search with the anchored law, read 15:33** (`scan4.jl`, `results/scan4_full.txt`, `scan4_thin.txt`; reserve 0.005 included, t below 0 = possible). Present thickness: ±0.10° t -0.0094, ±0.15° -0.0063, ±0.20° -0.0032, ±0.25° -0.0001; ±0.5° with 0.90 of the lifts -0.0013, 0.88 -0.0045, 0.85 -0.0092. Thinner: ±0.3° at 0.95 -0.0029, ±0.4° at 0.90 -0.0038, ±0.5° at 0.85 +0.0004, at 0.875 +0.0026, at 0.90 +0.0052. So about 0.1° of tolerance costs 5 % of the thickness.
**Checked next** (`queue2.sh`, one queue, hardest points first; the rest of c25 and l50 is not run, both have failed): **c50s** (points 1, 3, 6), **l50b** (±0.5°, 0.90 of the lifts, `s4_full_d_050_lifts_x_090.z`), **c25b** (±0.25°, full lifts, `s4_full_d_025.z`), both exported by `export4.jl`. Same rule as before: every margin above zero at the required lift and at both ends, the middle run within 0.01 of the lift.

**c50s (c50 as its fitted curve), point 1, read 15:54: holds** (`read2.jl c50s 0.5`). Required lift 0.50 at 0.293° (c50: 0.294°): +0.0218, +0.0130, +0.0044 (c50: +0.0227, +0.0140, +0.0054), all on the upper side at 0.76 chord; drag 0.009287, the same as c50's. The fit costs 0.0010 of margin, as the fast model said.

**l50b (±0.5° at the present thickness with 0.90 of the lifts, anchored law), point 1, read 16:10: holds** (`read2.jl l50b 0.5 0.9`). Required lift 0.45 at 0.553° (model 0.541°, lift missed by 0.0013; the old shape 0.0081): +0.0274, +0.0185, +0.0041 (nose, 0.012 chord); drag 0.009424 at lift 0.45. So the refitted law does what it should, and "10 % less lift" is again a possible way to ±0.5° at the present thickness; its other five points follow.

**c50s, point 3, read 16:23: holds** (`read2.jl c50s 0.5`). Required lift 0.19 at -0.725° (c50: -0.724°): +0.0171, +0.0105, +0.0042 (c50: +0.0177, +0.0111, +0.0046); drag 0.007826 (-1.29 %). Only point 6 is left for the curve.

**l50b, point 3, read 16:33: holds** (`read2.jl l50b 0.5 0.9`). Required lift 0.171 at -0.507° (model -0.522°, lift missed by 0.0016): +0.0161, +0.0099, +0.0039; drag 0.008017.

**c50s, point 6, read 16:46: holds** (`read2.jl c50s 0.5`). Required lift 0.13 at -0.603° (c50: -0.602°): +0.0196, +0.0441, +0.0042 (c50: +0.0203, +0.0449, +0.0051); drag 0.007412 (-1.36 %).

## 26 December, 16:46: c50 as one exact curve keeps ±0.5° at its three hardest points

Points 1, 3 and 6 of c50s: smallest margins +0.0044, +0.0042, +0.0042 (c50: +0.0054, +0.0046, +0.0051), drag -0.77, -1.29 and -1.36 % against iteration 62. The fit costs at most 0.0010, as the fast model said (0.0013). The other three points had 0.0055 to 0.0167 on c50 and were not run again. So the shape to be built is `spline/c50.json` (degree 4, 75 control points).

**c25b (±0.25° at the present thickness and full lifts, anchored law), point 1, read 16:57: holds** (`read2.jl c25b 0.25`). Required lift 0.50 at 0.808° (model 0.808°, lift missed by 0.0001): +0.0141, +0.0099, +0.0051 (nose, 0.012 chord); drag 0.009595, +2.52 % against iteration 62. So the first statement, "about ±0.25° is possible at the present thickness", is right at the hardest point after all, with the right lift law; it costs 2.5 % of drag there. Its other five points follow.

**l50b, point 6, read 17:16: holds** (`read2.jl l50b 0.5 0.9`). Required lift 0.117 at -0.464° (model -0.460°, lift missed by 0.0004): +0.0151 (lower side of the nose), +0.0380, +0.0084; drag 0.007595.

**l50b, point 5, read 17:33: holds** (`read2.jl l50b 0.5 0.9`). Required lift 0.162 at -0.482° (model -0.488°, lift missed by 0.0007): +0.0237, +0.0175, +0.0079; drag 0.008005.

**c25b, point 3, read 17:48: holds** (`read2.jl c25b 0.25`). Required lift 0.19 at -0.267° (middle run -0.266°, lift missed by 0.0002): +0.0111, +0.0081, +0.0051 (all at 0.76 chord, the hinge region); drag 0.008036, +1.36 % against iteration 62.

**l50b, point 2, read 18:00: holds** (`read2.jl l50b 0.5 0.9`). Required lift 0.234 at -0.125° (middle run -0.125°): +0.0465, +0.0404, +0.0091 (0.07 chord); drag 0.008330, +1.13 %. Only point 4 is left.

**l50b, point 4, read 18:48: holds** (`read2.jl l50b 0.5 0.9`). Required lift 0.333 at 0.240° (middle run 0.228°, lift missed by 0.0012): +0.0587, +0.0525, +0.0077 (0.07 chord); drag 0.008839, +0.99 %.

## 26 December, 18:48: l50b holds at all six points

The present thickness (10.0 %) stands ±0.5° if every required lift is cut to 0.90 of today's: smallest margin at the end of the range +0.0039 (point 3), then +0.0041 (point 1, nose), +0.0077, +0.0079, +0.0084 and +0.0091. Drag at the reduced lift 0.69 to 1.15 % above iteration 62 at full lift, so the ratio of lift to drag falls by about 11 %. For comparison c50 (8.85 % thick, full lifts): smallest +0.0046 (point 3), drag 0.6 to 1.3 % below iteration 62.

**c25b, point 5, read 19:07: holds** (`read2.jl c25b 0.25`). Required lift 0.18 at -0.321° (middle run -0.317°, lift missed by 0.0004): +0.0145, +0.0115, +0.0086 (all at 0.76 chord); drag 0.008028, +1.44 %.

**c25b, point 6, read 19:23: holds** (`read2.jl c25b 0.25`). Required lift 0.13 at -0.299° (middle run -0.285°, lift missed by 0.0015): +0.0376, +0.0350, +0.0151 (0.13 chord); drag 0.007614, +1.34 %. Points 2 and 4 are left.

**c25b, point 2, read 19:51: holds** (`read2.jl c25b 0.25`). Required lift 0.26 at -0.241° (middle run -0.252°, lift missed by 0.0012): +0.0149, +0.0119, +0.0089 (all at 0.76 chord); drag 0.008397, +1.94 %. Only point 4 is left.

**c25b, point 4, read 20:07: holds** (`read2.jl c25b 0.25`). Required lift 0.37 at 0.252° (middle run 0.234°, lift missed by 0.0019): +0.0267, +0.0237, +0.0208 (all at 0.76 chord); drag 0.008953, +2.30 %.

## 26 December, 20:07: the three options, all verified at all six points in the low-speed solver

| option | angle held | smallest margin | drag against iteration 62 |
|---|---|---|---|
| c50 / `spline/c50.json`: 8.85 % thick, full lifts | ±0.5° | +0.0046 (point 3); as one exact curve +0.0042 (points 1, 3, 6 run) | -0.6 to -1.3 % |
| l50b: 10.0 % thick, lifts x 0.90 | ±0.5° | +0.0039 (point 3) | +0.69 to +1.15 %, at the smaller lift |
| c25b: 10.0 % thick, full lifts | ±0.25° | +0.0051 (points 1 and 3) | +1.34 to +2.52 % |

So half a degree costs either 11 % of the thickness (and saves drag) or a tenth of the lift; at the present thickness and lift a quarter of a degree is what was shown, for 1.3 to 2.5 % of drag. The choice is the user's (asked 26 December, 13:35).

**Pictures of the other two options, 26 December, 20:09** (`picture_options_p3.sh`, `pictures/l50b_p3_up.png`, `c25b_p3_up.png`; Airfoil Lab's Standard mesh, point 3, at the upper end of the range): lowest wall pressure coefficient -0.3280 (l50b, +0.5°) and -0.3270 (c25b, +0.25°), limit -0.33. Sent by Telegram.

## 27 December, 10:53: the user has chosen option C

Asked at 10:50 with the three options of the table above (A c50, B l50b, C c25b), the user answered "1 C": **present thickness (10.0 %), full lifts, ±0.25°.** c50 and l50b stay on file, not carried further. The change of angle stays a user input (26 December); the tolerance *shown* for this section is 0.25°, not the 0.5° set there for now.
Next, as for c50: c25b without its flap angles as one exact curve (`spline_define.jl`, tolerance 1e-5), the fast model's margins on it, then the curve itself in the low-speed solver. Rule, written before the fit: every margin above zero at the required lift and at ±0.25°, middle run within 0.01 of the lift; at **all six points** this time, since this is the section to be built. Expected: margins at most 0.0013 smaller than c25b's (+0.0051 at points 1 and 3), so it holds (0.9). If a point fails: a tighter fit (5e-6), not a new shape. Then the CAD file (STEP) and its check.

**c25b as one curve, 27 December, 11:01** (`spline/c25b.json`, `c25b_fit.txt`; same tools as for c50). Tolerance 1e-5 chord: degree 4, 75 control points, largest distance 9.80e-6, 7 extremes of the curvature along the outline (4 between 0.1 and 0.95 chord), nose radius 0.00466 (the points: 0.00435); the shape has the same nose and number of extremes as c50's curve. Fast model, curve against points: margins change by -0.0014 to +0.0007, the largest loss at point 1 (upper end) and a gain at point 4.
Six flapped sections cut from the curve: `sections/c25bs`. Angles of the runs: not the fast model's, but those at which the solver gave c25b the required lift (0.808, -0.241, -0.267, 0.252, -0.321, -0.299°), and 0.25° either side (`cases.txt`; the model's are in `cases_law3.txt`). Runs by `verify.sh`, points 1, 3, 6, 2, 5, 4; the same solver version as all shapes before (lam1, 47c2941).

**c25bs, point 1, read 11:39: holds** (`read2.jl c25bs 0.25`). Required lift 0.50 at 0.808° (c25b: 0.808°): +0.0131, +0.0089, +0.0047 (c25b: +0.0141, +0.0099, +0.0051), all on the upper side at 0.76 chord; drag 0.009596 (c25b: 0.009595). The curve costs 0.0010 at most.

## 27 December, 11:39: the real chord is 0.5 m, so the six conditions have other Reynolds numbers

The user, asked for the chord and the flap: **"1 0.5 metres, 2 smooth"**. The smooth bend is what was designed (0.66 to 0.84 chord), so nothing changes there.
The chord does. The six points are Ng et al.'s (2025, table 1): Re, lift and cavitation number, for *their* foil. With their water (table 2: 1025 kg/m3, 1.22e-3 kg/(m s), 3.3 kPa, 0.3 m deep) the cavitation numbers fix the speeds, and speed and chord fix Re (`chord.jl`, `results/chord_050.txt`):

| point | σ | speed | Re so far | chord that belongs to it | Re at 0.5 m |
|---|---|---|---|---|---|
| 1 | 0.52 | 19.47 m/s, 37.8 kn | 3.5e6 | 0.214 m | 8.18e6 |
| 2 | 0.38 | 22.78 m/s, 44.3 kn | 5.0e6 | 0.261 m | 9.57e6 |
| 3 | 0.33 | 24.44 m/s, 47.5 kn | 6.0e6 | 0.292 m | 10.27e6 |
| 4 | 0.44 | 21.17 m/s, 41.1 kn | 4.0e6 | 0.225 m | 8.89e6 |
| 5 | 0.33 | 24.44 m/s, 47.5 kn | 6.0e6 | 0.292 m | 10.27e6 |
| 6 | 0.32 | 24.82 m/s, 48.2 kn | 8.0e6 | 0.384 m | 10.43e6 |

Every check of this section so far was at the smaller Re. At the larger one the layer is thinner: more lift at one angle (JXfoil +0.004 to +0.029), a smaller angle for the same lift, less drag, and other pressures at the bend. **So "holds" is not shown for the user's foil yet.**
What does not follow from the chord: the required lifts and the depth are still the published ones, not the user's boat.

**Plan, written before the runs** (`verify_re.sh`, set `c25bt` = the six sections of the curve, `c25bs`, at the Re of the last column). Same solver, mesh, trips and rule: at all six points every margin above zero at the required lift and at ±0.25°, middle run within 0.01 of the lift. The angles: moved by JXfoil's change of lift, scaled after point 1 by what the solver finds there. The old queue is stopped after point 3 (points 6, 2, 5 and 4 of the curve at the old Re are not run: they would answer a question that no longer counts).
- **All six hold:** the section stands as it is, and the CAD files go out.
- **One fails:** the section is tuned again at the right Re with the fast model hung up at these runs, thickness and lifts unchanged, and checked at all six points again.
Expected: the pressure at the bend (0.76 chord) gets a little lower, as a thinner layer rounds the corner less; margins 0.001 to 0.004 smaller, so point 1 and 3 are near zero: holds everywhere 0.5. Drag 6 to 12 % lower than at the old Re.

**c25bs, point 3 at the old Re, read 11:50: holds.** Required lift 0.19 at -0.268° (c25b: -0.267°): +0.0106, +0.0076, +0.0046; drag 0.008036. So the exact curve keeps c25b's margins to 0.0005 at points 1 and 3 and to 0.0010 at the middle: the curve is not in question.

**c25bt (0.5 m chord), point 1, read 11:50: FAILS** (`read2.jl c25bt 0.25`). Re 8.18e6, required lift 0.50 at 0.520° (old Re: 0.808°; middle run 0.583°, lift 0.5066): -0.0007, -0.0051, -0.0095, all on the upper side at 0.76 chord; drag 0.008250 (-14 % against the old Re). Expected were margins 0.001 to 0.004 smaller; they are 0.014 smaller. Why: at the smaller angle the front carries less and the bend more, and the layer that rounded the bend is thinner. The lift at 0.808° rises by 0.0305, JXfoil said 0.0294 (ratio 1.04).

**The plan's second branch, refined before any further run (11:51):** the first thing to try is the flap angle alone, point by point, because then the section and its curve stay as they are (`scan5.jl flaps`: scan4's model hung up at the runs of c25bt). At point 1 a flap turned up moves load from the bend to the front. Foretold smallest margins (−d, 0, +d), read 11:51: up by 0.40° +0.0183, +0.0143, +0.0108; by 0.45° +0.0204, +0.0164, +0.0125; by 0.50° +0.0224, +0.0184, +0.0097, where the nose takes over at +d and then falls by about 0.005 for each further 0.05°. **Taken: 0.40°**, a step back from that edge, because the nose is the place where the model is least certain. (Corrected at once: the first version of this line gave three numbers written before the output was read, the last one wrong.)
So: (1) the other five points run on as they are, they are the model's anchors; (2) new flap angles where a point fails or where its smallest foretold margin gains more than 0.002; (3) these run in the solver by the same rule, set `c25bf`; (4) only if flaps do not suffice, the shape (`scan5.jl run`).

**c25bf, point 1 (flap up by 0.40°), read 12:25: HOLDS.** Required lift 0.50 at 0.645° (foretold 0.660°; middle run lift 0.5015): +0.0199, +0.0157, +0.0117, all upper side at 0.76 chord; foretold +0.0183, +0.0143, +0.0108, so the model is 0.0009 to 0.0016 on the safe side here. Drag 0.008224 (as drawn 0.008250). The flap alone cures point 1.

**c25bt, point 3 as drawn, read 12:25: FAILS, by little.** Required lift 0.19 at -0.387°: +0.0031, -0.0001, -0.0032, all upper side at 0.76 chord; drag 0.007344.
Flap angles for point 3 by the model (steps of 0.02°): the best is up by 0.32°: foretold +0.0095, +0.0064, +0.0032. Beyond that the smallest margin falls again, at +d on the upper side near 0.13 chord. **So point 3 has no more than about 0.003 to give by the flap, the size of the model's own error: it may hold or not.** Point 3's solver run with -0.32° started (12:26), set c25bf.
If it holds by the rule (every margin above zero) the section stays as it is, and the small room at point 3 is told to the user. If not, the shape is tuned as planned (`scan5.jl run`).

**c25bf, point 3 (flap up by 0.32°), read 13:11: HOLDS, with little room.** Required lift 0.19 at -0.281° (foretold -0.275°): +0.0093, +0.0062 (upper side, 0.76 chord), +0.0027 (upper side, 0.13 chord); foretold +0.0095, +0.0064, +0.0032. Drag 0.007340.

**c25bt, point 6 as drawn, read 13:11: HOLDS.** Required lift 0.13 at -0.351°: +0.0332, +0.0306, +0.0159; drag 0.007285. By the model a flap turned down by 0.30° would raise the smallest margin to +0.0212 (gain 0.005, more than the 0.002 of the plan): it runs with the last of the other points, not before them, because point 6 holds already.

So far at 0.5 m: points 1 and 3 hold with new flap angles, 6 as drawn; 2 is running, 5 and 4 wait. The section itself is unchanged.

**c25bt, the last three points as drawn, read 13:52** (`read2.jl c25bt 0.25`). Smallest margins are all on the upper side at 0.76 chord:

| Point | Required lift | Angle | -0.25° | 0 | +0.25° | Drag | |
|---|---|---|---|---|---|---|---|
| 2 | 0.26 | -0.406° | +0.0045 | +0.0013 | -0.0018 | 0.007522 | FAILS |
| 4 | 0.37 | +0.019° | +0.0131 | +0.0099 | +0.0067 | 0.007799 | HOLDS |
| 5 | 0.18 | -0.440° | +0.0066 | +0.0034 | +0.0003 | 0.007337 | HOLDS |

**So as drawn, at 0.5 m, points 1, 2 and 3 fail and 4, 5 and 6 hold.** All six anchors are now there. New flap angles for the rest by the plan's rule (point fails, or gains more than 0.002), each a step on the bend's side of the best, because the nose is where the model is least certain. Foretold margins (-d, 0, +d) at the change taken:

| Point | Change of flap | -0.25° | 0 | +0.25° | Gain of the smallest |
|---|---|---|---|---|---|
| 2 | -0.84° (best -0.92°) | +0.0214 | +0.0182 | +0.0150 | 0.017 |
| 4 | -0.56° (best -0.60°) | +0.0249 | +0.0218 | +0.0187 | 0.012 |
| 5 | -0.36° (best -0.40°) | +0.0138 | +0.0106 | +0.0076 | 0.007 |
| 6 | +0.40° (best +0.36°) | +0.0265 | +0.0238 | +0.0209 | 0.005 |

They run in the solver now, set c25bf, order 2 5 4 6. If all hold, the six flap angles of c25bf are option C's settings at 0.5 m.

**c25bf, points 2 and 5, read 15:04: both HOLD.** Point 2 (flap up by 0.84°): required lift 0.26 at -0.130°, +0.0212, +0.0181, +0.0151 (foretold +0.0214, +0.0182, +0.0150), drag 0.007501. Point 5 (up by 0.36°): 0.18 at -0.321°, +0.0136, +0.0105, +0.0074 (foretold +0.0138, +0.0106, +0.0076), drag 0.007333. Point 4 is running, 6 follows.

**c25bf, point 4 (flap up by 0.56°), read 15:14: HOLDS.** Required lift 0.37 at 0.201°: +0.0251, +0.0220, +0.0189 (foretold +0.0249, +0.0218, +0.0187); drag 0.007777. Only point 6 is left.

**c25bf, point 6 (flap down by 0.40°), read 15:44: HOLDS, SO ALL SIX POINTS HOLD at 0.5 m chord.** Required lift 0.13 at -0.484°: +0.0264, +0.0237, +0.0210 (foretold +0.0265, +0.0238, +0.0209); drag 0.007285. The set's smallest margins at +0.25°: +0.0117, +0.0151, +0.0027, +0.0189, +0.0074, +0.0210 for points 1 to 6. **Option C's flap angles at 0.5 m are 0.234, -4.452, -6.009, -2.271, -6.169, -7.083°** (sections/c25bf/cases.txt).

**CAD, 500 mm, sent to the user 15:44** (`cad/`): hydrofoil_C_section.stp and .igs (the section without flap, degree 4, 75 control points; STEP read back within 0.0050 mm of the design's points, IGES control points equal to STEP's to 6e-14 mm), hydrofoil_C_positions.csv (flap, pitch, margins), position_k_points.dat (drawn and pitched, within 0.0004 mm of the section the solver was given), hydrofoil_C.png. The table with the earlier flap angles is in `cad/old_flap_angles/`: not to be used. The trailing edge is closed, with no thickness; the builder will need one, which is not computed.

## 30 December, 21:38: what does margin for a second solver cost? (user, 30 December: "2 yes")

The hydrofoil solver reads the lowest pressure of option C 0.007 lower than the low-speed solver at conditions 3 and 5 (`../cross_20261230/R2.md`); condition 3 is then short by 0.0007 (design angle) and 0.0039 (+0.25°), i.e. 47.2 instead of 47.5 knots. Offered to the user, who said yes: work out the price of an allowance of 0.008 in every margin.
**As it stands** (c25bf, low-speed solver, smallest margin of each point): +0.0117, +0.0151, **+0.0027**, +0.0189, **+0.0074**, +0.0210. So points 3 and 5 are short of 0.008, by 0.0053 and 0.0006.
**Search** (`scan6.jl`: scan5.jl's model, hung up at c25bt's runs at the 0.5 m Reynolds numbers; shape and flaps free): model margin of at least 0.010 at all points and angles (0.008 + 0.002 for the model, whose worst miss on the unsafe side was 0.0005 at c25bf). Tried: as it is; thickness x 0.99 to 0.90; lifts x 0.99 to 0.94; tolerance ±0.20°, ±0.15°, ±0.10°.
**Rule for a shape to be shown to the user, written before the search:** (a) low-speed solver, Fine mesh, all six points: every margin at least 0.008 at the required lift and ±0.25°, middle run within 0.01 of the lift; (b) hydrofoil solver at points 3 and 5: every margin above zero; (c) its drag at the required lifts beside c25bf's from the same solver runs (0.008224, 0.007501, 0.007340, 0.007777, 0.007333, 0.007285). The section in the user's hands (`cad/`) is not touched.

**Search read, 30 December 21:45** (`scan6.jl`, two rounds, 12 tries; model margins with nothing taken off, smallest over the angles, all six points; `results/scan6_rounds.txt`):

| Change | Smallest margin of the six points |
|---|---|
| c25bf by the model | +0.0032 (solver +0.0027) |
| best shape, present thickness | +0.0064 |
| thickness x 0.99 / 0.98 / 0.97 / 0.96 / 0.95 | +0.0076 / 0.0090 / 0.0111 / 0.0126 / 0.0131 |
| lifts x 0.99 / 0.98 / 0.97 / 0.96 | +0.0081 / 0.0097 / 0.0113 / 0.0129 |
| tolerance ±0.20° / ±0.15° | +0.0096 / 0.0127 |

So 0.008 is NOT to be had at the present thickness, the full lift and ±0.25° together; about 2 to 3 % of thickness, 1 to 2 % of lift, or a tolerance of ±0.20° buys it. What it costs in drag the model cannot say.
Solver runs (`export6.jl`, `verify_f.sh`): `s6t` = thickness x 0.97 (9.64 % at the middle station instead of 9.93 %), all six points, judged by (a) to (c); `s6n` = best shape at the present thickness, to show how far one gets for nothing but drag (it cannot meet (a) by the model). Order s6t 3 1 5, s6n 3 1 5, then the rest.

**30 December 22:52, first solver points of `s6t`** (low-speed solver, Fine mesh, `read2.jl s6t 0.25`):

| Point | Lift | Margin at -0.25 / 0 / +0.25° | Drag | c25bf's drag |
|---|---|---|---|---|
| 1 | 0.50 | +0.0207 / +0.0165 / +0.0122 | 0.008145 | 0.008224 (-1.0 %) |
| 3 | 0.19 | +0.0167 / +0.0135 / +0.0104 | 0.007280 | 0.007340 (-0.8 %) |

Both meet (a). The hydrofoil solver has points 3 and 5 of `s6t` in work beside it (`cross_20261230/r2_s6t.sh`, read with `r2s_read.jl`; angles -0.431 and -0.469 ± 0.25°, about where c25bf had its lift in that solver).

**30 December 22:58, `s6t` point 5** (lift 0.18 at -0.401°): +0.0170 / +0.0138 / +0.0106, drag 0.007275 (c25bf 0.007333, -0.8 %). The three points with the least room all meet (a). So the room is not bought with drag but with thickness: 3 % less, which at the same laminate is about 9 % less bending stiffness (thickness to the third power).

**30 December 23:02, `s6n` point 3** (present thickness): +0.0122 / +0.0091 / +0.0060, drag 0.007335 (c25bf: +0.0093 / +0.0062 / +0.0027, 0.007340). So the present thickness gives 0.003 more room at this point for nothing; (a)'s 0.008 is not met, as the model said (+0.0064).

**30 December 23:51, `s6t` in the hydrofoil solver** (256 x 128, three angles, residuals below 2e-9; `cross_20261230/r2s_read.jl`):

| Condition | Section | Margin at -0.25 / 0 / +0.25° | Drag |
|---|---|---|---|
| 3 | c25bf | +0.0022 / -0.0013 / -0.0056 | 0.007560 |
| 3 | **s6t** | **+0.0088 / +0.0056 / +0.0025** | 0.007502 (-0.8 %) |
| 5 | c25bf | +0.0067 / +0.0035 / +0.0002 | 0.007555 |
| 5 | **s6t** | **+0.0091 / +0.0059 / +0.0027** | 0.007497 (-0.8 %) |

Rule (b) MET: every margin above zero in the second solver. The second solver reads the lowest pressure 0.0079 lower in all six, the same offset as for c25bf (0.0069 to 0.0083). Points 2, 4 and 6 of rule (a) still wait for the card.

**31 December 01:33, `s6n` (present thickness, shape free) points 1 and 5 read, low-speed solver, Fine mesh.** Margins at -0.25 / 0 / +0.25°, drag:

| Point | `s6n` | drag | c25bf | drag |
|---|---|---|---|---|
| 1 | +0.0149 / +0.0105 / +0.0063 | 0.008218 | +0.0199 / +0.0157 / +0.0117 | 0.008224 |
| 3 | +0.0122 / +0.0091 / +0.0060 | 0.007335 | +0.0093 / +0.0062 / +0.0027 | 0.007340 |
| 5 | +0.0213 / +0.0182 / +0.0072 | 0.007326 | +0.0136 / +0.0105 / +0.0074 | 0.007333 |

At the present thickness the smallest margin of these three points rises from 0.0027 to 0.0060 for no drag (all three within 0.1 %): room is taken from point 1 and given to point 3. The 0.008 of rule (a) is not met, as the model said. Points 2, 4, 6 of both shapes wait for the card.

**31 December 06:02, `s6t` points 2 and 6, `s6n` points 2 and 4 read** (low-speed solver, Fine mesh, `read2.jl <set> 0.25`). Margins at -0.25 / 0 / +0.25°, drag:

| Point | Shape | Margins | Drag | c25bf's margins | c25bf's drag |
|---|---|---|---|---|---|
| 2 | `s6t` | +0.0163 / +0.0131 / +0.0099 | 0.007452 | +0.0212 / +0.0181 / +0.0151 | 0.007501 (-0.7 %) |
| 6 | `s6t` | +0.0430 / +0.0405 / +0.0205 | 0.007226 | +0.0264 / +0.0237 / +0.0210 | 0.007285 (-0.8 %) |
| 2 | `s6n` | +0.0284 / +0.0253 / +0.0195 | 0.007494 | +0.0212 / +0.0181 / +0.0151 | 0.007501 (-0.1 %) |
| 4 | `s6n` | +0.0319 / +0.0287 / +0.0175 | 0.007767 | +0.0251 / +0.0220 / +0.0189 | 0.007777 (-0.1 %) |

`s6t` meets rule (a) at five points of six (smallest +0.0099); point 4 has no runs, because its first try waited an hour for the card and gave up, and is repeated after `s6n` point 6. `s6n`: five points of six read, smallest +0.0060 (point 3).

**31 December 08:39, the last two points read, the table is COMPLETE** (low-speed solver, Fine mesh, `read2.jl <set> 0.25`): `s6t` point 4 +0.0203 / +0.0170 / +0.0138, drag 0.007726 (c25bf 0.007777, -0.7 %); `s6n` point 6 +0.0396 / +0.0361 / +0.0166, drag 0.007280 (c25bf 0.007285, -0.1 %).

Smallest margin of each point over the three angles:

| Point | c25bf (option C) | `s6n` (present thickness) | `s6t` (thickness x 0.97) |
|---|---|---|---|
| 1 | +0.0117 | +0.0063 | +0.0122 |
| 2 | +0.0151 | +0.0195 | +0.0099 |
| 3 | **+0.0027** | **+0.0060** | +0.0104 |
| 4 | +0.0189 | +0.0175 | +0.0138 |
| 5 | +0.0074 | +0.0072 | +0.0106 |
| 6 | +0.0210 | +0.0166 | +0.0205 |
| **smallest** | **+0.0027** | **+0.0060** | **+0.0099** |
| mean drag of the six | 0.007577 | 0.007570 (-0.1 %) | 0.007517 (-0.8 %) |

**Rule of 30 December:** `s6t` meets (a) at all six points (every margin at least 0.008, middle runs within 0.0034 of the lift) and (b) (hydrofoil solver, points 3 and 5: every margin above zero, smallest +0.0025); (c) its drag is 0.7 to 1.0 % lower. It may be shown to the user. `s6n` does not meet (a) at points 1, 3 and 5 (0.0063, 0.0060, 0.0072) and has not been through the hydrofoil solver.
**Answer to the question asked:** 0.008 more room costs no drag; it costs 3 % of the thickness, about 9 % of the bending stiffness at the same laminate. At the present thickness the smallest margin can be raised from 0.0027 to 0.0060 for nothing. The user decides; `cad/` untouched.

## 31 December, 10:46: the user has chosen the thinner section

Asked with the table above, the user answered **"3 % thinner"**: `s6t` (thickness x 0.97, full lifts, ±0.25°) replaces option C as the section to be built. Option C and its CAD files stay on file.
Next, as for option C: `s6t` without its flap angles as one exact curve (`spline_define.jl`, tolerance 1e-5), the fast model's margins on it, six flapped sections cut from the curve (set `s6c`), and the curve itself in the solvers, then the CAD files (chord 500 mm) and their check.
**Rule, written before the fit:** the one the shape was chosen by, now for the curve: (a) low-speed solver, Fine mesh, all six points: every margin at least 0.008 at the required lift and at ±0.25°, middle run within 0.01 of the lift; (b) hydrofoil solver at points 3 and 5: every margin above zero. If a point fails (a): first that point's flap angle alone (the curve stays), then a tighter fit. No CAD file goes out as final before (a) and (b) are read. Expected: the curve costs 0.0014 at most, so the smallest margin stays above 0.0085 (0.85); point 2, with 0.0099, has the least to give.

**31 December, 10:49, `s6t` as one curve** (`spline/s6t.json`, `s6t_fit.txt`): tolerance 1e-5 chord, degree 4, 75 control points, largest distance 9.80e-6, nose radius 0.00464 (the points: 0.00426), 9 extremes of the curvature along the outline, 6 of them between 0.1 and 0.95 chord (option C: 7 and 4). Fast model at the 0.5 m Reynolds numbers (`curve6.jl`), curve against points: the smallest margin of a point changes by -0.0008 to +0.0006; the least of all is +0.0104 (point 3).
Set `s6c`: six flapped sections cut from the curve, flap angles 0.485, -3.676, -5.838, -1.583, -5.790, -7.515°, angles those at which the solver gave `s6t` its lift, ±0.25°. Runs: low-speed solver, order 2 3 5 1 4 6 (`verify_f.sh`, waits for the card); hydrofoil solver at points 3 and 5 on the processor (`cross_20261230/r2_s6c.sh`).

**2026-12-31 11:21 Madrid, s6c: rule (b) MET, two of six points of rule (a) read.** Hydrofoil solver (`cross_20261230/r2k.log`, `r2k_read.jl`), room at -0.25 / 0 / +0.25 degrees: condition 3 +0.0094 / +0.0063 / +0.0032, condition 5 +0.0097 / +0.0065 / +0.0034; the points-only section s6t had +.0088/.0056/.0025 and +.0091/.0059/.0027. Low-speed solver: condition 2 +0.0161 / +0.0128 / +0.0097 (drag 0.007452), condition 3 +0.0161 / +0.0129 / +0.0098 (drag 0.007280); both above 0.008, middle runs within 0.0002 of the lift. Drawing tools `cad97.jl`, `cad97_table.jl`, `cad97_picture.jl`, `cad97_check_iges.jl` (option C's with the new names, output `cad_s6t/`; CADDIR for a draft); draft of the section's curve read back: STEP within 0.00500 mm of the 2401 design points, IGES equal to the STEP to 6e-14 mm.

**2026-12-31 12:02 Madrid, s6c PASSES both rules; the final section is option C made 3 % thinner, as one exact curve** (`results/s6c_read.txt`). Low-speed solver, Fine mesh, turbulent from the nose:

| condition | lift | flap (deg, + down) | room -0.25 / 0 / +0.25 deg | drag |
|---|---|---|---|---|
| 1 | 0.50 | 0.485 | 0.0200 / 0.0157 / 0.0114 | 0.008146 |
| 2 | 0.26 | -3.676 | 0.0161 / 0.0128 / 0.0097 | 0.007452 |
| 3 | 0.19 | -5.838 | 0.0161 / 0.0129 / 0.0098 | 0.007280 |
| 4 | 0.37 | -1.583 | 0.0209 / 0.0176 / 0.0144 | 0.007726 |
| 5 | 0.18 | -5.790 | 0.0163 / 0.0132 / 0.0100 | 0.007275 |
| 6 | 0.13 | -7.514 | 0.0422 / 0.0396 / 0.0196 | 0.007226 |

Every room at least 0.008 (rule a), every middle run within 0.0002 of its lift. Hydrofoil solver, conditions 3 and 5: least room 0.0032 and 0.0034 (rule b; option C: -0.0056 and 0.0002). Least room of the two solvers together: 0.0032 at condition 3. **Drawing files, sent to the user** (`cad_s6t/`): hydrofoil_C97_section.stp and .igs (without flap, 500 mm chord, thickness 48.50 mm = 0.0970, option C 49.92 mm; STEP read back within 0.00500 mm of the 2401 design points, IGES equal to it), hydrofoil_C97_positions.csv, position_k_points.dat (within 0.0004 mm of the section the solver was given), hydrofoil_C97.png. Option C's files (`cad/`) stay, superseded. Pressure picture of condition 5 in the second solver: `pictures/room_c25bf_s6c_p5.png`. The trailing edge is closed, as in option C: the builder's thickness there is not computed.
