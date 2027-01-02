# Exact derivatives of the panel method against differences of two calculations

**In one sentence:** the program's derivatives of the lift by thickness and camber are right to seven digits without friction when everything runs in double precision, and those by camber and angle agree to about 1 % with friction; for thickness with friction this test could not decide, and the derivative by the angle was not tested in double precision.

## What is tested
An optimiser needs to know how the lift changes when the shape changes a little. The program carries these changes exactly through its own calculation. The test compares them with the plain way: calculate twice with slightly different shapes and take the difference.

## The reference
Differences of our own program. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil, version of 10 December 2026 |
| Equations | with friction: XFOIL's own, the default of that day. Today's default has other equations; its derivatives are tested by the package's own tests, not here |
| Runs | NACA 0012: 5 degrees without friction; 4 and 10 degrees at Re 6 million with free transition |
| Derivatives | of the lift coefficient by thickness (all ordinates scaled), by camber (a half sine of 1 % of the chord) and by the angle |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Without friction, as the program runs: by thickness | 0.0535 | 0.0563 | +5.26 % | 0.0100 % | **does not agree** |
| Without friction, as the program runs: by camber | 0.122 | 0.125 | +2.16 % | 0.0100 % | **does not agree** |
| Without friction, as the program runs: by angle, per degree | 0.120 | 0.120 | +0.113 % | 0.0100 % | **does not agree** |
| Without friction, in double precision: by thickness | 0.0564 | 0.0564 | 0 % | for information |  |
| Without friction, in double precision: by camber | 0.125 | 0.125 | 0 % | for information |  |
| With friction, 4 degrees: by camber | 0.117 | 0.117 | -0.310 % | 2.00 % | agrees |
| With friction, 4 degrees: by angle, per degree | 0.111 | 0.110 | -1.02 % | 2.00 % | agrees |
| With friction, 10 degrees: by camber | 0.136 | 0.136 | -0.0250 % | 2.00 % | agrees |
| With friction, 10 degrees: by angle, per degree | 0.120 | 0.120 | +0.0417 % | 2.00 % | agrees |
| With friction, 4 degrees: by thickness (the differences are not settled) | 0.0245 | 0.0291 | +18.6 % | for information |  |
| With friction, 10 degrees: by thickness (the differences are not settled) | -0.116 | -0.105 | +9.94 % | for information |  |
<!-- end of results -->

Limits: written before the runs, 0.01 % without friction and 2 % with friction.

![Differences with ever smaller steps](results/steps.png)

## What to keep in mind
- **The three misses come from the limit, not from the derivatives.** The program normally runs partly in single precision. The difference of two such lifts is mostly rounding (circles), so it cannot confirm a derivative to 0.01 %. The limit was written without thinking of that. In double precision the differences settle (triangles) and agree with our derivative in all seven printed digits. An independent reviewer confirmed this with another section and another change of shape.
- The derivative that the program gives in normal use differs from the double-precision one by 0.06 % (thickness) and 0.005 % (camber). That is its real error there.
- **By thickness with friction nothing is shown.** The two steps tried differ from each other by 13 to 27 %, so there is no reference. Our values lie 10 to 19 % away from the smaller step. A test in double precision is still to be made.
- The flow with friction has transition points that move. Close to a place where transition jumps, no derivative has a meaning.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
The package's tests contain derivative checks of this kind, with and without friction, and run after every change:

```
julia --project=third_party/JXfoil third_party/JXfoil/test/runtests.jl
```

The comparison of precisions is `studies/jxfoil_battery_20261211/a3a_precision.jl`, run with the same project. The settings are in `setup/cases.toml`.
