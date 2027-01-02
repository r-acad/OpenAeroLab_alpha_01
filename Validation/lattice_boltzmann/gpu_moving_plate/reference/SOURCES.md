# Sources

The reference is an exact solution of the equations of motion, known as Stokes' first problem: a fluid moves as a whole along a wall, and the wall begins to hold it at time 0. At the distance d from the wall and the time t the speed over that far away is erf(d / (2 sqrt(nu t))), with the viscosity nu. The displacement thickness of the slowed layer is 2 sqrt(nu t / pi).

| File | Content |
|---|---|
| `profile.csv` | the error function, computed by Simpson's rule with 400 parts |
| `summary.csv` | zeros: no error at any place |
| `place.csv` | 1: the thickness over the exact one |

Units: cells and steps. Viscosity 0.005 cells squared a step, so the thickness is 3.909 cells after 2400 steps and 5.528 after 4800.

Uncertainty: none of the formula. The solution holds for a channel without end; ours has an inflow, whose uniform stream keeps the layer thin near it. By 2400 steps the stream has gone 192 cells and by 4800 steps 384, so only places more than twice as far from the inflow are read. The two layers are far thinner than the channel, which is 240 cells high.
