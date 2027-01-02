# NACA 66(mod)-312 at 8 degrees: clouds of vapour with the older solver

**In one sentence:** clouds do leave the sheet, but the sheet grows to the whole chord instead of 0.60, and the pressure swings once in 2.7 passages of the stream instead of 2.0.

## What is tested
At 8 degrees the sheet of vapour on this section grows, is cut off by water flowing back under it, and leaves as a cloud, 18 times a second. It is the best known test of this kind. The older of our two cavitation solvers marches in time on the graphics card.

**Only the tables of this run survive;** pictures and flow fields are deleted.

## The reference
Cavitation tunnel of the French Naval Academy, chord 150 mm, 5.33 m/s ([sources](reference/SOURCES.md)). The time of one swing comes from the pressure at the wall, the length from pictures. Lift in time was not published at this angle.

## Our calculation
| | |
|---|---|
| Solver | the older cavitation solver, version of 27 September 2026; 32 bit |
| Fluid | water and vapour in a stand-in liquid: density ratio 100 instead of about 43,000, liquid Mach 0.2 |
| Cavitation number | 1.25, ours at the outlet, the tunnel's in the test section |
| Tunnel | frictionless walls 1.28 chords apart, as in the test |
| Turbulence | SST model without any correction for the mixture |
| Mesh | 256 x 96 cells, 0.2 thousandths of a chord at the wall |
| Run | 10 passages of the stream; the first 3 are not counted for the length, the first 2 for the swing |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Time of one swing of the pressure at 0.20 chord, passages of the stream | 1.97 | 2.70 | +36.8 % | 10.0 % | **does not agree** |
| Largest length of the sheet, chords | 0.600 | 1.04 | +0.440 | 0.0600 | **does not agree** |
| Strouhal number: largest length over time of one swing | 0.304 | 0.385 | +26.7 % | 10.0 % | **does not agree** |
| Largest length, the run two weeks earlier | 0.600 | 1.02 | +0.422 | for information |  |
<!-- end of results -->

Limits written before the run: 10 % for each.

![Length, pressure and lift in time](results/history.png)

## What to keep in mind
- **Do not call this cloud shedding as in the test.** Three clouds left in 7 passages, 0.5 and 5.3 passages apart: no regular cycle. The volume of vapour swings once in 1.6 passages, the pressure once in 2.7.
- **The run is short, and the swing of 2.7 passages flatters it.** In a window of 8 passages only swings of 4.1, 2.7 or 2.0 passages can be told apart. The figure shows what really happens: the sheet falls back at 3.5 and again at 9.2, 5.7 passages apart. The length misses by far in any case.
- An earlier run, on 13 September with an older version, gave the same swing and a length of 1.02.
- Claims of agreement from August and early September 2026 (18 to 22 swings a second) are withdrawn: they used a section of the wrong scale or a wrong cavitation number, and no tunnel walls.
- The mesh was not varied. The section was 1.9 % longer than the chord used for the coefficients, because the published table ends there.
- Without vapour the older solver misses this section too: [lift 20 % too high, drag up to 38 % too low](../naca66mod312_wetted/README.md). The newer solver was tried on the [stable sheet at 6 degrees](../naca66mod312_sheet/README.md), not on these clouds.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and compared the tunnel's frequency with the paper's table 1. The raw files are deleted, so our numbers rest on dated notes. No correction was asked for.

## Repeat it
With an NVIDIA card: [`setup/run.sh`](setup/run.sh), about 6 hours.
