# Hydrofoil section C, 3 % thinner (31 December 2026)

A hydrofoil section of 0.5 m chord and 9.7 % thickness (48.5 mm) with a trailing-edge flap, designed so that the water does not boil on it (cavitate) at any of six operating conditions, also when the angle of the flow is up to 0.25° off. It replaces [section C](../hydrofoil_C/README.md), which has 10.0 % and too little room at condition 3. The conditions are published figures for an AC75 yacht of the America's Cup (Ng et al., Journal of Sailing Technology 10(1), 2025, tables 1 and 2); they are listed below.

![The section and its six flap positions](hydrofoil_C97.png)

| File | What it is |
|---|---|
| `hydrofoil_C97_section.stp`, `.igs` | the section as an exact curve (B-spline of degree 4, 75 control points), in millimetres |
| `section_curve.json` | the same curve in chords, as the Airfoil Lab and the solvers read it |
| `section_points.dat` | the section as points, in chords; these are the points the curve was fitted to, up to 0.005 mm off it |
| `positions/` | the outline in millimetres with the flap at each condition |
| `hydrofoil_C97_positions.csv` | lift, Reynolds number, flap angle, angle and margins of each condition |

## The six conditions

Water of 1025 kg/m³ and a vapour pressure of 3.3 kPa, foil 0.3 m below the surface. The lift coefficient, the cavitation number and the water are the paper's; the Reynolds numbers are those of a 0.5 m chord at these speeds.

| Condition | Speed (knots) | Cavitation number | Lift coefficient | Reynolds number (million) |
|---|---:|---:|---:|---:|
| 1 | 37.8 | 0.52 | 0.50 | 8.18 |
| 2 | 44.3 | 0.38 | 0.26 | 9.57 |
| 3 | 47.5 | 0.33 | 0.19 | 10.27 |
| 4 | 41.1 | 0.44 | 0.37 | 8.89 |
| 5 | 47.5 | 0.33 | 0.18 | 10.27 |
| 6 | 48.2 | 0.32 | 0.13 | 10.43 |

- The paper gives these lift coefficients for smaller foils (chords of 0.21 to 0.38 m by its Reynolds numbers). A foil of 0.5 m with the same load needs less lift per area, so the lifts here are on the high side for it.
- The paper has a seventh condition, a manoeuvre with a lift coefficient of at least 1.30 at 2° and the flap 10° down. This section was not designed for it and will not reach it.

**The flap has no gap and no hinge line.** The rear part turns about the point 375.0 mm behind the nose and 13.0 mm above the nose-to-tail line, and the skin bends smoothly from 330 to 420 mm. All figures below hold for a sealed, flexible skin of that length, not for a hinged flap.

## What was computed

Margin: how far the lowest pressure coefficient stays above the limit at which the water boils. Low-speed solver, Fine mesh, flow made turbulent at 1 % of the chord, on the curve of the drawing files:

| Condition | Lift coefficient | Flap (deg, + down) | Lowest allowed Cp | Margin | Margin, angle +0.25° | Drag coefficient |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 0.50 | 0.485 | -0.52 | 0.0157 | 0.0114 | 0.008146 |
| 2 | 0.26 | -3.676 | -0.38 | 0.0128 | 0.0097 | 0.007452 |
| 3 | 0.19 | -5.838 | -0.33 | 0.0129 | 0.0098 | 0.007280 |
| 4 | 0.37 | -1.583 | -0.44 | 0.0176 | 0.0144 | 0.007726 |
| 5 | 0.18 | -5.790 | -0.33 | 0.0132 | 0.0100 | 0.007275 |
| 6 | 0.13 | -7.514 | -0.32 | 0.0396 | 0.0196 | 0.007226 |

The second solver (`solvers/hydrofoil`) was run at all six conditions. The section holds there too, with less room: it reads the lowest pressure 0.007 to 0.009 lower than the first at the design angle, and 2 to 3.5 % more drag at conditions 1, 2, 4 and 6.

| Condition | Margin | Margin, angle +0.25° | Section C, angle +0.25° |
|---|---:|---:|---:|
| 1 | 0.0063 | 0.0017 | not computed |
| 2 | 0.0050 | 0.0017 | not computed |
| 3 | 0.0063 | 0.0032 | -0.0039 |
| 4 | 0.0088 | 0.0054 | not computed |
| 5 | 0.0065 | 0.0034 | 0.0002 |
| 6 | 0.0330 | 0.0240 | not computed |

**Mesh check (1 January 2027).** Conditions 1, 3 and 5 were computed with the low-speed solver on meshes of 56,000, 127,000 (the one used above) and 288,000 cells. The remaining uncertainty of the lowest pressure is 0.0008 or less, far below the margins in the first table. In the second solver a finer mesh raised the margin of section C at condition 3 by 0.0006 to 0.0017; section C97 was not repeated on it.

## What to know before using it

- **The room is small.** By the second solver only 0.0017 is left at conditions 1 and 2 with the angle 0.25° too high, and 0.0032 at condition 3. That is less than the difference between the two solvers. At condition 1, 0.06 knots more speed or 3 cm less depth uses it up; at condition 2, 0.1 knots or 4.5 cm; at condition 3, 0.25 knots, 0.1 m, or the flap about 0.15° off. Waves in the surface of a few hundredths of a millimetre over 50 mm do the same.
- **The water surface is close.** At 0.3 m (0.6 of the chord) a fast foil gives less lift at the same angle than in deep water, by something like a tenth. The pitch or the flap must make up for it, and that takes room. It is not in the figures.
- **A third method, the panel method JXfoil, leaves less room.** It was computed again on 2 January 2027, because JXfoil (like XFOIL) had given too little lift on sections with a closed trailing edge, as this one has. Transition at 1 % of the chord, 320 panels; 160 panels give the same within 0.002, except at condition 1 with the angle too high (-0.0134):

  | Condition | Margin | Margin, angle +0.25° | Lowest pressure there at |
  |---|---:|---:|---|
  | 1 | 0.0173 | -0.0004 | the nose |
  | 2 | 0.0037 | 0.0001 | 0.84 chord, upper side |
  | 3 | 0.0032 | -0.0001 | 0.84 chord, upper side |
  | 4 | 0.0112 | 0.0078 | 0.83 chord, upper side |
  | 5 | 0.0030 | -0.0005 | 0.84 chord, upper side |
  | 6 | 0.0281 | 0.0236 | 0.16 chord, upper side |

  At the required lift the section holds at all six conditions in this method too. With the angle 0.25° too high the limit is just reached at conditions 1, 2, 3 and 5: **the full tolerance of 0.25° is shown by two of three methods, not by all.** Its drag is 3 to 5 % higher than in the first table. It is the simplest of the three methods.
- These are two-dimensional computations. The foil's tips, the strut, the free surface, waves, roughness, quick changes of angle and how the foil bends are not in them.
- Nothing has been tested in water. Strength was not computed: the lifts above mean 20 to 49 kN on each metre of span. The section is 3 % thinner than section C and so less stiff.
- The trailing edge is drawn without thickness. The thickness a builder needs there was not computed.
