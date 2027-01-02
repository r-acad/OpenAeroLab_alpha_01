# A single bubble: collapse and oscillation

**In one sentence:** the optional bubble model of the older cavitation solver gives the time of collapse of an empty bubble and the frequency of a gas bubble as the exact solutions do, the frequency to the 0.05 % to which it can be read.

## What is tested
Vapour bubbles in water do not follow the pressure at once: the water around them must be pushed aside. The model describes this inertia. If it is right, an empty bubble collapses in a known time and a gas bubble swings like a spring with a known frequency.

## The reference
Two exact solutions ([sources](reference/SOURCES.md)).

## Our calculation
| | |
|---|---|
| Equations | the bubble equations of `src/cmesh/cmesh_rayleigh_plesset.jl`, called as the solver calls them, in its 32-bit precision |
| Collapse | no gas, no surface tension, no friction; 200,000 steps in the unit of time; collapse is counted when the radius falls below one hundredth |
| Oscillation | gas at 1.4 as exponent, started 1 % too large; 2,000 steps a period |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Time of collapse | 0.915 | 0.915 | -0.000109 % | 1.50 % | agrees |
| Period of the oscillation | 3.07 | 3.07 | 0 % | 2.00 % | agrees |
| Radius during the collapse, largest distance | see figure | see figure | 0 (largest of 22 points) | 0.0100 | agrees |
| Radius during three swings, largest distance | see figure | see figure | +0.000194 (largest of 73 points) | for information |  |
<!-- end of results -->

Limits: 1.5 % for the collapse and 2 % for the period stand in the test of August 2026. The limit for the radius (0.01) was set with this report.

![Collapse, oscillation and error](results/bubble.png)

## What to keep in mind
- **No cavity flow in this folder uses this model.** They all use a simpler one, which forms vapour in proportion to the pressure below the vapour pressure. This case says nothing about them.
- Only the equations of one bubble are tested, not their coupling with the flow.
- The time steps are those of this test, not the solver's. From about 100 steps on the error falls nearly as the fourth power of their number (3.7 between the last two).
- In the oscillation the exact solution holds for very small swings. At 1 % ours differs by 0.0002 of the radius, as it should.
- The model gives a bubble without gas no natural frequency, as it must.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, read the set-up and repeated the calculation with the same result. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
A few seconds on any computer, from the repository's folder:

```
julia --startup-file=no Validation/code_verification/bubble_collapse_and_oscillation/setup/bubble.jl my_results
```
