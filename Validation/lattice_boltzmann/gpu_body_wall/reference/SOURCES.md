# Sources

The reference is an exact solution of the equations of motion, known as Stokes' first problem: a uniform stream is held by a wall from time 0 on. At the distance d from the wall and the time t the speed over that far away is erf(d / (2 sqrt(nu t))), and the friction is U sqrt(nu / (pi t)) for a density of 1. U is the speed of the stream beside the plate, read 30 to 40 cells from the surface at the eight places where the speeds are read: 1.07 to 1.08 times the speed given at the inflow after 1200 steps, 1.11 to 1.12 times after 2400. The plate and the slowed layers narrow the box, and its top and bottom are frictionless walls. The friction is the one of an endless plate that holds a stream of this last speed; the stream was slower before.

| File | Content |
|---|---|
| `profile.csv` | the error function for 2400 steps and the viscosity 0.005, by Simpson's rule with 400 parts |
| `exact.csv` | the wall at its place (0 cells inside the fluid); first cell and friction over the exact ones (1) |

The plate is 768 cells long, not endless. Behind its front edge a steady layer begins, whose friction is that of Blasius, 0.332 U sqrt(nu U / x). The reference friction is the larger of the two at each place, added up over the plate. Compared with an endless plate this adds 4 % after 1200 steps and 9 % after 2400; the true value between the two laws is known to about 3 %.
The speeds are read 300 to 600 cells behind the inflow, further than the stream has gone from the front edge.
