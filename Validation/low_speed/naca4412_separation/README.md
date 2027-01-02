# NACA 4412: separated flow at the trailing edge, hot-wire measurements

**In one sentence:** at the largest lift of this tunnel our default gives the lift within 2.7 %, but not the pressure: the tunnel's is lower by 0.1 to 0.15 on both sides, and by more over the rear third, where the layer separates; the optional stall correction separates at 54 % of the chord, far too early, and loses 18 % of the lift.

## What is tested
Whether the solver gets the flow near the stall right, not only the lift. Here the layer itself was measured, with a hot wire that flew through the air behind the crest.

## The reference
Coles and Wadcock, 1979, one angle, taken from NASA's Turbulence Modeling Resource. Strips made the layer turbulent at 2.5 % of the chord (upper) and 10.3 % (lower side). See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model |
| Two models | the program's default, and its option against late separation (the stall correction of Griffin and others, 2026, with their constant 0.275) |
| Stream | 13.87 degrees, Re 1.52 million |
| Transition | default: turbulent from the nose (a second run laminar over the first 1 % of the chord); correction: laminar over the first 1 %, and for the layer up to the tunnel's strips |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, sharp trailing edge, far boundary open |
| Runs | 27 and 28 December 2026, settled; the default in 174 steps, one to two minutes on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Default: lift | 1.67 | 1.62 | -2.72 % | 5.00 % | agrees |
| Default: pressure coefficient, upper side, mean distance | see figure | see figure | 0.199 (mean of 29 of 31 points) | 0.0500 | **does not agree** |
| Default: pressure coefficient, lower side, mean distance | see figure | see figure | 0.118 (mean of 19 of 21 points) | 0.0500 | **does not agree** |
| Default: separation, against the first line with backward flow | 0.897 chord | 0.788 chord | -0.109 chord | for information |  |
| Default: momentum thickness of the layer on six lines | see figure | see figure | 8.89 % (mean of 6 points) | for information |  |
| Default, laminar over the first 1 %: lift | 1.67 | 1.65 | -1.21 % | for information |  |
| Default, laminar over the first 1 %: pressure coefficient, upper side, mean distance | see figure | see figure | 0.186 (mean of 29 of 31 points) | for information |  |
| Default, laminar over the first 1 %: pressure coefficient, lower side, mean distance | see figure | see figure | 0.127 (mean of 19 of 21 points) | for information |  |
| Default, laminar over the first 1 %: separation, against the first line with backward flow | 0.897 chord | 0.806 chord | -0.0911 chord | for information |  |
| With the stall correction: lift | 1.67 | 1.37 | -18.1 % | for information |  |
| With the stall correction: pressure coefficient, upper side, mean distance | see figure | see figure | 0.400 (mean of 29 of 31 points) | for information |  |
| With the stall correction: pressure coefficient, lower side, mean distance | see figure | see figure | 0.0463 (mean of 19 of 21 points) | for information |  |
| With the stall correction: separation, against the first line with backward flow | 0.897 chord | 0.538 chord | -0.359 chord | for information |  |
| With the stall correction: momentum thickness of the layer on six lines | see figure | see figure | 29.1 % (mean of 6 points) | for information |  |
| NASA's CFL3D, nearly the same model as our default: lift | 1.67 | 1.62 | -3.13 % | for information |  |
| NASA's CFL3D, nearly the same model as our default: pressure coefficient, upper side, mean distance | see figure | see figure | 0.202 (mean of 31 points) | for information |  |
| NASA's CFL3D, nearly the same model as our default: pressure coefficient, lower side, mean distance | see figure | see figure | 0.123 (mean of 21 points) | for information |  |
| NASA's CFL3D, nearly the same model as our default: separation, against the first line with backward flow | 0.897 chord | 0.776 chord | -0.121 chord | for information |  |
| NASA's CFL3D, nearly the same model as our default: momentum thickness of the layer on six lines | see figure | see figure | 9.56 % (mean of 6 points) | for information |  |
<!-- end of results -->

Limits: none was written for this comparison before the runs, so the common limits of this folder apply ([list](../../README.md)), to the default only. NASA's CFL3D, with nearly the same model as our default, misses the same two by the same amounts. Against that code our default agrees in lift, separation, pressure, friction and drag, against NASA's second one, FUN3D, not in the drag ([that case](../naca4412_nasa_code/README.md)).

![Pressure along the wall](results/pressure.png)

![Displacement and momentum thickness of the layer](results/layer.png)

![Our flow, turbulent from the nose; orange: it runs backwards](results/flow.png)

## What to keep in mind
- **Why this matters for the other cases.** With the stall correction the largest lift of several sections comes out right ([NACA 4412 at Re 3 million](../naca4412_re3m/README.md), for example). Here, where the layer was measured, the correction makes it three times too thick at 68 % of the chord and lets it separate a third of the chord too early. So it gives good largest lifts for a wrong reason. It stays an option, switched off by default.
- **The tunnel's pressure is lower than ours on both sides,** by 0.15 to 0.2 above and 0.1 below over most of the chord, and NASA's CFL3D shows the same. In the lift the two cancel. Such a shift is what a small tunnel would cause, but that is our guess. Over the rear third the upper side differs more: there the tunnel's pressure stays flat and ours goes on rising.
- **The layer.** Our default's layer grows as NASA's does. Against the measured one its momentum thickness is right within 7 % up to 79 % of the chord and 13 to 16 % too small behind.
- **The default does not stand with the tunnel's own strips.** From a fresh start it does not settle; raised slowly to this angle it stands at a lift of 1.53 or 1.51, and marched in time it holds for 4 chord lengths and then swings between 0.7 and 2.3. Turbulent from the nose or from 1 % on it settles. The correction settles laminar over the first 1 % (1.366) and with the strips (1.364); turbulent from the nose (third picture) it did not meet the stop, though its lift stood still at 1.333.
- **NASA calls this case "somewhat weak"** and wants it compared "only in a qualitative sense": the tunnel was small, and its walls changed the flow. The measured velocities were scaled by 0.93 to fit the pressures.
- The place of separation was not measured. The six hot-wire lines show backward flow first at 90 % of the chord and none at 84 %, so it lies between, or a little ahead of 84 % right at the wall.
- **Missing:** the same on the Fine mesh, and with a second turbulence model (Spalart-Allmaras). These runs are queued. No mesh check until then.
- Two pressure holes on each side, at the very nose and the very tail, lie outside our outermost wall points and are not compared.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source.

## Repeat it
From the repository's folder, with an NVIDIA card (one to two minutes):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/naca4412_separation my_results
```

For the correction set `lowspeed_separation = "corrected"` in [`setup/run.toml`](setup/run.toml). The app's settings cannot give a place of transition; the runs with a laminar stretch and the reading of the layer used internal tools.
