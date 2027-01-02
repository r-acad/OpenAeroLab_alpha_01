# Small disturbances of a steady flow near the stall

**In one sentence:** the predicted decay and frequency of a very small disturbance agree with a march in time within 0.1 %; for a disturbance of 1 %, the first one tried, the frequency is 15.5 % too high and misses its limit.

## What is tested
Near the stall a solver can settle on a flow that would not last. `solvers/low_speed_stability` takes the exact matrix of a settled flow and says how small disturbances grow or die away. This case asks whether the slowest one really does what the matrix says.

## The reference
The prediction itself: a decay rate of 0.0930 per chord passage and a Strouhal number of 0.0160. At the step of the march the time scheme makes 0.0928 of the rate; that is the figure in the table. So this checks the theory's program, not the flow model. See [the sources](reference/SOURCES.md).

The march in time is a [special program](setup/march_in_time.jl), not the solver's own march. It uses the solver's equations and not the linear theory, but it takes the time term from the program under test. A wrong time term would change prediction and march alike and would not show. The solver's own march is independent of that term. It was run once, with the disturbance of 1 %, for half a period. That is enough to compare the curve, not to read a frequency: a free fit gives a decay rate 9 % and a frequency 21 % too high.

## Our calculation
| | |
|---|---|
| Steady flow | GA(W)-1, Re 2.2 million, 16 degrees, one degree past the largest lift; SST with the stall correction; 51,792 cells; lift 1.436974 |
| March in time | the steady flow plus a small share of the slowest mode; second-order time scheme, step 0.5 chord passages, 60 chord passages (one period) |
| The solver's own march | disturbance 1 %, 628 steps of at most 0.1 chord passages, 30 chord passages in all |
| Reading | a decaying oscillation fitted to the lift from 2 chord passages on; for the solver's own march the predicted curve is laid over the lift, only its start fitted |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Decay rate, disturbance 0.002 % | 0.0928 | 0.0928 | +0.000770 % | 15.0 % | agrees |
| Strouhal number, disturbance 0.002 % | 0.0160 | 0.0160 | +0.00161 % | 5.00 % | agrees |
| Decay rate, disturbance 0.02 % | 0.0928 | 0.0928 | +0.00742 % | 15.0 % | agrees |
| Strouhal number, disturbance 0.02 % | 0.0160 | 0.0160 | +0.0165 % | 5.00 % | agrees |
| Decay rate, disturbance 1 % (the first run) | 0.0928 | 0.0884 | -4.72 % | 15.0 % | agrees |
| Strouhal number, disturbance 1 % (the first run) | 0.0160 | 0.0185 | +15.5 % | 5.00 % | **does not agree** |
| The solver's own march, disturbance 1 %, 2 to 30 chord passages: lift against the predicted curve | see figure | see figure | +2.08 % of the start (largest of 565 points) | 10.0 % of the start | agrees |
| Decay rate, disturbance of the other sign, -1 %, over 39.5 chord passages only | 0.0928 | 0.0619 | -33.3 % | for information |  |
<!-- end of results -->

Limits: 15 % for the rate, 5 % for the frequency, and 10 % of the start for the predicted curve laid over the lift where a run is too short to show the frequency; all written before the first run.

![Lift after a small disturbance](results/decay.png)

## What to keep in mind
- **The first run missed.** With a disturbance of 1 % the frequency was too high, and with the sign turned over the decay was slower by a third and the frequency 40 % too low. The smaller disturbances were tried afterwards: 0.2 % (that run ended after 23 chord passages, too short to read a frequency; its decay was slower by a fifth, see `results/decay.csv`), 0.02 % and 0.002 %. A check of the equations showed why: from about 0.2 % on, cells in the wake flip between two branches of the turbulence model, and the answer is no longer in proportion.
- So the prediction holds for very small disturbances. For larger ones it gives the direction (the flow returns) and the order of the rate, no more.
- With the disturbance of 1 % the solver's own march and the special program do not give the same curve: they differ by up to 11 % of the start, at 10 chord passages, and by 2 % at 30. The 2 % in the table are left after the start of the predicted curve was fitted to each run by itself.
- In the runs with 1 %, -1 % and 0.2 % a few steps could not be solved fully: 4, 9 and 11 steps, with a remainder of the equations of up to 2.8e-4 instead of below 1e-6. The last two runs ended early because such a step did not close. With 0.02 % and 0.002 % every step closed.
- What a large push does at this angle is not known: two marches with 20 % stopped after one chord passage.
- Only a decaying case was checked. No steady flow with a growing disturbance was found on this mesh.
- One mesh. The runs were made with the solver of 31 December 2026 and have not been repeated.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and read the set-up. On 2 January 2027 a second one fitted the marches again and asked for the solver's own march and for what is said above about the time term. The corrections were made the same day and have not been reviewed again.

## Repeat it
About an hour on four threads and 12 GB of memory, from the repository's folder (`steps.sh` was put together from the stored runs and has not been run as a whole):

```
bash Validation/code_verification/small_disturbance_growth/setup/steps.sh my_results
```
