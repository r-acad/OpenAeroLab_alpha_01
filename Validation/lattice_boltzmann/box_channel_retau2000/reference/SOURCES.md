# Sources

**Lee, M.; Moser, R. D.: Direct numerical simulation of turbulent channel flow up to Re_tau = 5200. Journal of Fluid Mechanics 774 (2015), pages 395-415.** Data of the Oden Institute's turbulence database, free with citation: <https://turbulence.oden.utexas.edu/channel2015/data/>, files `LM_Channel_2000_mean_prof.dat` and `LM_Channel_2000_vel_fluc_prof.dat`, downloaded in November and December 2026.

| File | From | How |
|---|---|---|
| `profile.csv` | both files | every value copied by a program to six figures; about one point in seven kept |
| `whole_channel.csv`, bulk speed | the mean profile, all 384 points | our integral over the height (trapezoid rule): 21.80 friction speeds |
| `whole_channel.csv`, the other columns | | follow from the balance of forces and from symmetry |

The direct simulation resolves all eddies. Its own uncertainty in the mean speed is far below the differences shown here. Its friction Reynolds number is 1994.8 over the full half-width; ours was set to 1990.6, which changes the bulk speed by less than 0.01.
The complete files are not copied here; get them at the address above.
