# Sources

**Lee, M.; Moser, R. D.: Direct numerical simulation of turbulent channel flow up to Re_tau = 5200. Journal of Fluid Mechanics 774 (2015), pages 395-415.** Data of the Oden Institute's turbulence database, free with citation: <https://turbulence.oden.utexas.edu/channel2015/data/>, file `LM_Channel_2000_mean_prof.dat`, downloaded in November 2026.

| File | From | How |
|---|---|---|
| `profile.csv` | the mean profile | every value copied by a program to six figures; about one point in seven kept |
| `whole_channel.csv`, bulk speed | the mean profile, all 384 points | our integral over the height (trapezoid rule): 21.80 friction speeds |
| `whole_channel.csv`, the other columns | | follow from the balance of forces: in a steady channel the walls take exactly the driving force |

The friction Reynolds number of the reference is 1994.8, ours 2000; that changes the mean speed by about 0.01.
