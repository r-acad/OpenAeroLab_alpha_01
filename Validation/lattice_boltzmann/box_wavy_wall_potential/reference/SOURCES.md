# Sources

The reference is exact: the flow without friction between a wave z = a cos(2 pi x / L) and a flat wall at the height L above it. The stream function is a series of 24 waves, each of which is zero on the upper wall and fulfils the flow equation; their strengths are fitted so that the lower wall is a stream line. It is met there to 2e-13 of the stream (3e-7 for the steepest wave). The pressure follows from the speed (Bernoulli).

The series is calculated by the same program that runs the case, [`setup/wavy_wall.jl`](../setup/wavy_wall.jl). No publication was used.

`pressure.csv` is the exact pressure at the middles of the cells nearest to the wall, with the mean taken off. `exact.csv` holds the zero errors.
