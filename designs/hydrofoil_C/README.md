# Hydrofoil section C (December 2026)

A hydrofoil section of 0.5 m chord and 10.0 % thickness with a trailing-edge flap, designed so that the water does not boil on it (cavitate) at any of six operating conditions, also when the angle of the flow is up to 0.25° off. The lifts and the depth are published figures for an AC75 yacht of the America's Cup.

![The section and its six flap positions](hydrofoil_C.png)

| File | What it is |
|---|---|
| `hydrofoil_C_section.stp`, `.igs` | the section as an exact curve (B-spline of degree 4, 75 control points), in millimetres |
| `section_curve.json` | the same curve in chords, as the Airfoil Lab and the solvers read it |
| `section_points.dat` | the section as points, in chords |
| `positions/` | the outline in millimetres with the flap at each condition |
| `hydrofoil_C_positions.csv` | lift, Reynolds number, flap angle, angle and margins of each condition |

## What was computed

Margin: how far the lowest pressure coefficient stays above the limit at which the water boils. Low-speed solver, Fine mesh, turbulent from the nose:

| Condition | Lift coefficient | Flap (deg, + down) | Lowest allowed Cp | Margin | Margin, angle +0.25° | Drag coefficient |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 0.50 | 0.234 | -0.52 | 0.0157 | 0.0117 | 0.008224 |
| 2 | 0.26 | -4.452 | -0.38 | 0.0181 | 0.0151 | 0.007501 |
| 3 | 0.19 | -6.009 | -0.33 | 0.0062 | 0.0027 | 0.007340 |
| 4 | 0.37 | -2.271 | -0.44 | 0.0220 | 0.0189 | 0.007777 |
| 5 | 0.18 | -6.169 | -0.33 | 0.0105 | 0.0074 | 0.007333 |
| 6 | 0.13 | -7.083 | -0.32 | 0.0237 | 0.0210 | 0.007285 |

## What to know before using it

- **Condition 3 has next to no room.** The second solver (`solvers/hydrofoil`) reads the lowest pressure about 0.007 lower than the first. By it, condition 3 is short of the limit by 0.0007 at the design angle and by 0.0039 at +0.25° (finer mesh; 0.0013 and 0.0056 on the mesh used for the other figures); condition 5 holds with 0.0035 and 0.0002. Therefore the [3 % thinner section](../hydrofoil_C97/README.md) replaces this one.
- These are two-dimensional computations. The foil's tips, the strut, the free surface, waves, roughness and how the foil bends are not in them.
- Nothing has been tested in water. Strength was not computed.
