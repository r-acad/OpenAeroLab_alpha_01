# The older cavitation solver: waves, a carried spot of vapour, and the source term

**In one sentence:** the two ends of the channel behave as they should, but sound waves run 2 to 4 % too slow or too fast, a spot of vapour that is only carried along disturbs the pressure more on finer meshes, and vapour forms with first order in time only.

## What is tested
Small tests with exact answers, for the older of our two cavitation solvers ([its water-tunnel runs](../../hydrofoil_and_cavitation/naca66mod_9pc_older_solver/README.md)):

1. **The ends of the channel.** A pressure pulse in still liquid runs into the outlet, where the pressure is fixed, or the open inlet. The outlet must send it back with the opposite sign, the inlet must let it out.
2. **The whole channel** with a section in it, liquid at rest: does a standing wave die out?
3. **Sound waves** in a half-and-half mixture of vapour and liquid.
4. **A smooth spot of vapour** carried along by a uniform stream. Pressure and speed must not change at all.
5. **Vapour forming or condensing** in one cell with nothing flowing.

## The reference
Exact solutions, or a much finer solution in 64 bit ([sources](reference/SOURCES.md)).

## Our calculation
| | |
|---|---|
| Solver | older cavitation solver, 32 bit; tests 3 to 5 version of 8 September 2026, tests 1 and 2 version of 14 September |
| Repeated | tests 1 and 5 with the public version on 1 January 2027, on the processor: the same digits as in September. The other rows are from September |
| Fluid | stand-in liquid, density ratio about 100 |
| Mesh | 400 cells along the channel (1), 256 x 96 (2), 16 to 64 cells a wave length (3), 80 to 320 cells (4), one cell (5) |
| Form of the solver | test 3 and part of test 4: first order in space; the flows past sections used the second-order form |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Share of a pulse that comes back from the outlet (fixed pressure) | -1.00 | -1.00 | -0.000607 | 0.100 | agrees |
| Share of a pulse that comes back from the open inlet | 0 | -0.00248 | -0.00248 | 0.0500 | agrees |
| Whole channel with a section in it: what is left of a standing wave after one more round trip | 0 | 0.126 | +0.126 | 0.100 | **does not agree** |
| Speed of a sound wave in a mixture at rest, 64 cells, error in per cent | 0 | 2.23 | +2.23 | 2.00 | **does not agree** |
| The same in a moving mixture | 0 | 3.69 | +3.69 | 2.00 | **does not agree** |
| Density of the same waves, mean error over their strength, 64 cells | 0 | 0.125 | +0.125 | 0.250 | agrees |
| A spot of vapour carried along: speed that should not arise, millionths (320 cells, short step) | 0 | 19.9 | +19.9 | 2.00 | **does not agree** |
| Order in time of the source term, seven cases | see figure | see figure | +0.0106 (largest of 7 points) | 0.200 | agrees |
| Order of the waves' density error, 32 to 64 cells | see figure | see figure | -0.150 (largest of 2 points) | for information |  |
| A rewritten form in 64 bit, never used: shock tubes that met every limit | 48.0 | 40.0 | -8.00 | for information |  |
<!-- end of results -->

Limits written before the runs.

![Waves, a carried spot, and vapour forming](results/tests.png)

## What to keep in mind
- **A carried spot gets worse, not better, on finer meshes and with shorter steps.** Nine of eleven runs broke the limit of 2 millionths; the two that kept it are a coarse one and one without any spot. The cause found: with 32 bit, very small changes of density round to nothing. A later version computes the pressure in 64 bit; the test was not repeated with it.
- **The whole channel is not settled.** The value lies between "quiet" (0.10) and "ringing" (0.20), the limits written before. After one round trip 0.5 % of the energy is left, so the measure, a ratio of two very small numbers, was badly chosen.
- **First order in time** is what the method promises for the source term, and it holds. But the solver as a whole cannot be called third order because its flow part is.
- A rewritten form in 64 bit, second order in the source term (1.99 to 2.00), passed 40 of 48 shock tubes. It never went into the solver.
- **The stand-in liquid has a side effect:** at density ratio 100 the vapour becomes denser than the liquid above 100 vapour pressures (5.3 times the stagnation pressure in the water-tunnel case).
- An independent program check was made of the waves in September; the page as a whole was not reviewed.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, read the set-up and repeated a part of the calculation with the same result.

## Repeat it
On the processor: [`setup/source_term.jl`](setup/source_term.jl) (seconds) and [`setup/pulse.jl`](setup/pulse.jl) (2 minutes for the outlet, 5 for the inlet). The commands stand at the top of each file. The other tests cannot be repeated from this folder.
