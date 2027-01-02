# Sources

**Lee, M.; Moser, R. D.: Direct numerical simulation of turbulent channel flow up to Re_tau = 5200. Journal of Fluid Mechanics 774 (2015), pages 395-415.** Data of the Oden Institute's turbulence database, free with citation: <https://turbulence.oden.utexas.edu/channel2015/data/>, file `LM_Channel_5200_mean_prof.dat`.

| File | From | How |
|---|---|---|
| `profile.csv` | that file | every value copied by a program to six figures; part of the points kept |
| `whole_channel.csv`, bulk speed | all 768 points | our integral over the height (trapezoid rule): 24.104 friction speeds |
| `whole_channel.csv`, the other columns | | follow from the balance of forces and from symmetry |

The direct simulation resolves all eddies. Its own uncertainty in the mean speed is far below the differences shown here. Its friction Reynolds number is 5185.9; ours was set to the same.
The complete file is not copied here; get it at the address above.
