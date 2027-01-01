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

The second solver (`solvers/hydrofoil`) was run at the two conditions with the least room. It reads the lowest pressure about 0.007 lower than the first:

| Condition | Margin | Margin, angle +0.25° | Section C, angle +0.25° |
|---|---:|---:|---:|
| 3 | 0.0063 | 0.0032 | -0.0039 |
| 5 | 0.0065 | 0.0034 | 0.0002 |

## What to know before using it

- **The room is small.** By the second solver 0.0032 is left at condition 3 with the angle 0.25° too high. That is less than the difference between the two solvers. Any one of these uses it up: 0.1 m less depth, 0.25 knots more speed, the flap about 0.15° off, or waves in the surface of a few hundredths of a millimetre over 50 mm.
- **The water surface is close.** At 0.3 m (0.6 of the chord) a fast foil gives less lift at the same angle than in deep water, by something like a tenth. The pitch or the flap must make up for it, and that takes room. It is not in the figures.
- A third method, the panel method JXfoil, gives margins of the same size at conditions 2 to 6 and 2 to 5 % more drag. At condition 1 it sees the limit passed at the nose. It is known to ask for too much angle on sections like this one, so this is a warning and not a finding.
- These are two-dimensional computations. The foil's tips, the strut, the free surface, waves, roughness, quick changes of angle and how the foil bends are not in them.
- Nothing has been tested in water. Strength was not computed: the lifts above mean 20 to 49 kN on each metre of span. The section is 3 % thinner than section C and so less stiff.
- The trailing edge is drawn without thickness. The thickness a builder needs there was not computed.
