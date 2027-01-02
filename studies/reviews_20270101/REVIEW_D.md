# Review D: hydrofoil section C97 (AC75, 3 % thinner than option C)

Independent reviewer D, 1 January 2027, started 11:27, written 2027-01-01 12:05 (machine clock, Madrid zone). No flow solver was run, nothing outside `D/` was changed. Scripts and printed output: `D/` (d1 to d12).

## Verdict: ACCEPT WITH CHANGES

The numbers in the README are right: every margin, drag and angle was reproduced from the stored pressures, and the drawing files agree with each other. What must change is the text. The second solver was not run where the room is least, and the README leaves out the conditions a user needs (speed, depth, hinge).

Words used: **margin** = lowest pressure coefficient (Cp) plus the cavitation number; above zero, the water does not boil. **First solver** = low-speed solver (k-omega SST model), Fine mesh. **Second solver** = hydrofoil solver (Spalart-Allmaras model).

## Findings, most serious first

**1. Misleading statement: the second solver was not run "at the two conditions with the least room"** (`PUB/designs/hydrofoil_C97/README.md:28`).
- By the README's own table (lines 21 to 26) condition 2 has the least room: 0.0128 at the lift and 0.0097 at +0.25°. Conditions 3 and 5, where the second solver was run, have 0.0129 / 0.0098 and 0.0132 / 0.0100. The sentence was true for option C. The author's log says of this section "point 2, with 0.0099, has the least to give" (`STUDY_LOG.md:403`).
- Condition 1 may be the larger risk. On the older section (ac75g, iteration 62) both solvers were run at all six conditions. Behind 0.70 chord the second solver read lower by 0.0078 at condition 1, against 0.0027 to 0.0035 at the other five (d9). C97's lowest pressure at condition 1 lies in that region (0.77 chord).
- My estimate of the second solver's margin at +0.25°, not a computation:
  - condition 2: about +0.003 (offset 0.0067, as at conditions 3 and 5);
  - condition 1: +0.004 with the older section's offset, about -0.007 if that offset has grown as much as it did at conditions 3 and 5 (2.2 to 2.5 times).
- So "holds at all six" is shown in one solver, and in two solvers only for conditions 3 and 5.
- **Needed:** the second solver at conditions 1 and 2 (three angles each), then 4 and 6. The mesh study now planned takes conditions 3, 5 and 1 (`PRIV/validation/mesh_family_20270101/PLAN.md:14`); condition 2 should be added there.

**2. Misleading by omission: the README does not say what the six conditions are.** It gives no speed, depth, water data or cavitation number by name; line 3 only says that lifts and depth are "published figures". Missing facts:
- Speeds 37.8 to 48.2 knots, depth 0.3 m, vapour pressure 3.3 kPa (Ng et al. 2025, tables 1 and 2; I read both tables in the PDF).
- 0.3 m is 0.6 of the chord. That near the surface, the simple high-speed formula for a lifting line gives about 13 % less lift at the same angle. Getting it back takes about 0.6° at condition 1 and 0.2° at condition 3, as much as the whole ±0.25° allowance or more. "Free surface not included" (line 38) does not tell a user this.
- The published lifts belong to Reynolds numbers of 3.5 to 8 million, that is to chords of 0.21 to 0.38 m. Here they are used at 0.5 m. The log says so (`STUDY_LOG.md`, 27 December, 11:39), the README does not.
- The paper's seventh condition is left out: the manoeuvre point, lift coefficient at least 1.30 at 2° and flap +10°. JXfoil gives this section 0.85 there (Re 1 million); JXfoil's lift is too low on such sections, so this is a warning, not a result.

**3. Margins against what is not covered.** The smallest margin in the second solver, 0.0032 at condition 3 and +0.25°, is used up by any one of these:

| Cause | Amount | Basis |
|---|---|---|
| less depth | 0.10 m | arithmetic (d1) |
| more speed | 0.23 knots | arithmetic (d1) |
| flap less far up than stated, lift held | about 0.15° | JXfoil (d10): 0.0023 per 0.1° |
| waves in the surface 50 mm long, mean to crest | 0.01 mm by thin-layer theory; JXfoil gives 0.005 to 0.011 for 0.05 mm | d7, d10 |

README line 37 ("The room is small") is honest but gives no such measure. Waviness, flap-angle tolerance and unsteady pitch are not named as limits. Roughness, waves, tips, strut, free surface, bending and trailing-edge thickness are.

**4. Hinge and bend are not in the README text.** The hinge point, (375.0, 12.96) mm by my fit, is stated nowhere in the folder. The picture alone says that the flap is a smooth bend from 330 to 420 mm. There is no gap and no separate flap nose, so the results hold only for a sealed, flexible skin 90 mm long. JXfoil estimate for a 20 mm bend: no loss at conditions 2 and 3, but 0.006 to 0.007 less margin in the bend at condition 1, where 0.0114 is available.

**5. Small: option C's comparison figure is from the coarser mesh.** -0.0056 (README line 32, and `hydrofoil_C/README.md:30`) was read on 256 x 128 cells. The finer mesh, read on 30 December 21:02 (`PRIV/validation/cross_20261230/R2.md`), gave -0.0039. About 0.0015 of the difference comes from a parabola laid through widely spaced points. This overstates what the thinner section gained. C97 itself has no finer-mesh run in either solver; its own reading does not depend on the parabola (0.0032 with and without).

**6. Small.**
- README line 17 says "turbulent from the nose"; the first solver's flow was made turbulent at 0.01 chord (run logs). Only the second solver is turbulent from the nose.
- `section_points.dat` holds the points before the curve was fitted, up to 0.0049 mm off the published curve. Harmless, but not said.
- The STEP and IGES files hold one curve, no surface, and carry the internal name `s6t`, not C97.
- Water data: 3.3 kPa belongs to water of about 26 °C, the viscosity to about 15 °C. At 15 °C (about 1.7 kPa) condition 3 would have 0.005 more room. This comes from the paper and is on the safe side.

## What was recomputed

| Claim | Author | Mine | Verdict |
|---|---|---|---|
| Reynolds numbers at 0.5 m, conditions 1 to 6 (million) | 8.18, 9.57, 10.27, 8.89, 10.27, 10.43 | 8.179, 9.567, 10.267, 8.891, 10.267, 10.426 | reproduced |
| Speeds (knots) | 37.8, 44.3, 47.5, 41.1, 47.5, 48.2 | 37.85, 44.27, 47.51, 41.14, 47.51, 48.24 | reproduced |
| Cavitation numbers and lifts | as in the paper | equal to table 1 | reproduced |
| Margins, first solver, 6 conditions x 3 angles | table, 4 decimals | equal in all 18 | reproduced |
| Angles for the lift, drag, first solver | csv, README | equal to the printed digits | reproduced |
| Margins, second solver, condition 3 | 0.0094 / 0.0063 / 0.0032 | the same | reproduced |
| Margins, second solver, condition 5 | 0.0097 / 0.0065 / 0.0034 | the same | reproduced |
| Option C, second solver, condition 3, +0.25° | -0.0056 | -0.0054; -0.0037 without the parabola | reproduced, see finding 5 |
| Second solver lower by "about 0.007" | 0.007 | 0.0067 at both conditions, all angles | reproduced |
| "two conditions with the least room" | 3 and 5 | 2, then 3, then 5 | **not reproduced** |
| Thickness | 48.5 mm, 9.7 % | 48.497 mm at 0.459 chord | reproduced |
| STEP and IGES against the curve | 6e-14 mm | STEP equal to the JSON curve (5e-13 mm), IGES to STEP 6e-14 mm | reproduced |
| Points against the curve | 0.0050 mm | 0.0049 mm | reproduced |
| Positions against the solver's sections | 0.0004 mm | 0.0007 mm at most | reproduced |
| Flap angles | csv | equal within 0.0005°, rotation about (375.000, 12.96) mm, misfit 0.0002 mm | reproduced |

**1. Conditions.** Reference pressure = atmosphere + water column at 0.3 m; limit = that less the vapour pressure, over the dynamic pressure; density 1025 kg/m³. Definitions are right and the same in design, README and runs. The study holds no load in newtons; the lift coefficients mean 20 to 49 kN per metre of span. Gravity across the section is left out (0.001 in Cp or less over the half thickness).

**2. Margins.** My own reader took Cp at every wall face as a parabola in the angle, then the lowest value along the whole wall, trailing edge included.
- The minimum between mesh points is treated correctly: the parabola changes the first solver's margins by 0.0001 at most. Leaving out the last 7 % of chord, as the author's reader does, changes nothing.
- All 18 runs of the first solver and the 6 of the second are settled.
- Compared with the solver difference on this section (0.0067), all margins of the first solver are larger, and the second solver's at +0.25° and at the lift are smaller. Compared with the top of the audit's range (0.018, at equal angle), only condition 6 stays above it at all three angles; condition 1 does at -0.25° only, as does condition 4.
- Mesh: the older section's finer meshes moved the first solver's lowest pressure by 0.0022 at condition 1 and 0.0002 at condition 3 (author's reading, not recomputed). Standard against Fine at condition 3 of an earlier shape: 0.002.

**Wording proposed:** "In the low-speed solver the lowest pressure stays above the limit at all six conditions, by 0.0097 or more, also with the angle 0.25° off. The second solver was run at conditions 3 and 5 only and leaves 0.0032 and 0.0034 there, less than the 0.007 by which the two solvers differ. Conditions 1, 2, 4 and 6 have been checked in one solver."

**3. Geometry.** One smooth curve: degree 4, no repeated inner knots, no corner, curvature continuous. Nose radius 2.32 mm (0.00464 chord). Trailing-edge angle 18.8°, closed. Thickness 3.6 mm at 0.98 and 1.8 mm at 0.99 chord. In the bend the tightest radius is 199 mm (condition 6), and every position stays smooth. "The flap's nose must be round" does not apply, because there is no separate nose.

**4. JXfoil at the required lift**, turbulent from 0.01 chord, five panel layouts (160 to 320 panels):

| Condition | Margin at the lift | Margin at +0.25° | Drag coefficient | First solver's drag |
|---|---|---|---|---|
| 1 | -0.074 to +0.002 | -0.183 to -0.082 | 0.00843 to 0.00857 | 0.008146 |
| 2 | +0.012 to +0.024 | +0.008 to +0.021 | 0.00767 to 0.00772 | 0.007452 |
| 3 | +0.009 to +0.016 | -0.002 to +0.005 | 0.00757 to 0.00759 | 0.007280 |
| 4 | +0.023 to +0.039 | +0.002 to +0.023 | 0.00789 to 0.00796 | 0.007726 |
| 5 | +0.009 to +0.016 | +0.005 to +0.013 | 0.00756 to 0.00759 | 0.007275 |
| 6 | +0.032 to +0.039 | +0.007 to +0.016 | 0.00756 to 0.00757 | 0.007226 |

- It supports: margins of the same size at conditions 2 to 6 at the lift, the lowest pressure at the same place (0.82 to 0.87 chord, but for one of the 25 cases), and drag 2 to 5 % higher than the first solver (second solver: 3 % higher).
- It does not decide the margins: they move by 0.007 to 0.015 with the panels at conditions 2 to 6, and neighbouring points scatter by about 0.01 in Cp.
- Condition 1 fails in it, at the nose. It needs 0.4 to 1.0° more pitch for the lift, and that shrinks as panels are added, so this is mostly its known lift weakness. The README does not mention the disagreement; it should, in one line.

**5. Limits stated in the README:** see findings 2 to 4.

**6. Rules before runs.** The log only ever grew: in 32 commits no line was removed.
- **Final section (s6c):** rule committed 31 December 10:50:51, first result 11:04:19. Proven.
- **Section at 0.5 m chord (c25bt):** rule committed 11:40:02, first result 11:43:51. Proven.
- **Chosen shape (s6t), rule (a):** the log dates it 30 December 21:38, but it was committed at 22:52:55, after the runs at conditions 3, 1 and 5 (21:50 to 22:48). For those three the order rests on the log alone; 2, 4 and 6 came later. The same holds for the first rule of 26 December.
- **Changes of the target**, all written down openly: ±0.5° became ±0.25° by the user's choice with results on the table; "above zero" became "at least 0.008" after option C failed in the second solver (stricter). The list of conditions for the second solver was not renewed for the new section (finding 1).

## Not checked
Conditions 1, 2, 4 and 6 in the second solver; finer meshes on C97; the solvers' equations and far-field treatment; strength; whether the public copy of the study equals the private one; JXfoil with 360 panels at condition 1 (no answer after about 5 minutes, stopped) and the manoeuvre point at Re 2 million (time limit). In `d5_geometry.out` the 0.007 to 0.008 mm between the solver's sections and the curve comes from my choice of nose point; `d11` removes it.
