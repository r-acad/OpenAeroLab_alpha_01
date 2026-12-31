# Hydrofoil section C, 3 % thinner (31 December 2026)

A hydrofoil section of 0.5 m chord and 9.7 % thickness (48.5 mm) with a trailing-edge flap, designed so that the water does not boil on it (cavitate) at any of six operating conditions, also when the angle of the flow is up to 0.25° off. It replaces [section C](../hydrofoil_C/README.md), which has 10.0 % and too little room at condition 3. The lifts and the depth are published figures for an AC75 yacht of the America's Cup.

![The section and its six flap positions](hydrofoil_C97.png)

| File | What it is |
|---|---|
| `hydrofoil_C97_section.stp`, `.igs` | the section as an exact curve (B-spline of degree 4, 75 control points), in millimetres |
| `section_curve.json` | the same curve in chords, as the Airfoil Lab and the solvers read it |
| `section_points.dat` | the section as points, in chords |
| `positions/` | the outline in millimetres with the flap at each condition |
| `hydrofoil_C97_positions.csv` | lift, Reynolds number, flap angle, angle and margins of each condition |

## What was computed

Margin: how far the lowest pressure coefficient stays above the limit at which the water boils. Low-speed solver, Fine mesh, turbulent from the nose, on the curve of the drawing files:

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
| 3 | 0.0063 | 0.0032 | -0.0056 |
| 5 | 0.0065 | 0.0034 | 0.0002 |

## What to know before using it

- **The room is small.** By the second solver 0.0032 is left at condition 3 with the angle 0.25° too high. That is less than the difference between the two solvers.
- These are two-dimensional computations. The foil's tips, the strut, the free surface, waves, roughness and how the foil bends are not in them.
- Nothing has been tested in water. Strength was not computed; the section is 3 % thinner than section C and so less stiff.
- The trailing edge is drawn without thickness. The thickness a builder needs there was not computed.
