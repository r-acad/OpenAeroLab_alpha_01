# Sources

The reference is exact: mass, momentum and energy balanced across a normal shock in a gas with constant specific heats (Rankine-Hugoniot relations), ratio of the specific heats 1.4, Mach number M in front:

- density behind over in front: 2.4 M² / (2 + 0.4 M²)
- pressure behind over in front: 1 + 2.8/2.4 (M² - 1)
- a shock that runs into gas at rest moves at M times the speed of sound in that gas

`states.csv` holds these states on both sides of a shock at place 2. `exact.csv` holds zeros, because the results are given as errors.
