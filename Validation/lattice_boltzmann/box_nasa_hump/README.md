# NASA's wall-mounted hump, flow that leaves the wall and returns

**In one sentence:** the turbulence box gives the length of the separated flow behind the hump within 2 %, where steady methods make it about 40 % too long, but the speed profiles behind the hump are off by twice what we had allowed.

## What is tested
The flow over a smooth hump on a tunnel floor leaves the wall at a sharp bend in the rear and comes back to it behind the hump. Steady methods (RANS) mix too little there and make the separated flow too long; this is a known weakness of all of them. The box resolves the large eddies and should do better.

## The reference
Wind tunnel, NASA's workshop CFDVAL2004, case 3 without flow control. The flow leaves the wall at 0.665 and returns at 1.10 chord, each to 0.005, so the length 0.435 is known to about 2 %. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | turbulence box: large eddies resolved, WALE model for the small ones, friction from a wall law |
| Stream | chord Reynolds number 936,000; layer 0.1 chord thick at the inflow, 1.1 chords ahead of the hump, with made-up eddies |
| Box | 3 chords long, 0.2 wide (repeats sideways), as high as the tunnel; upper wall shaped as NASA gives it, without friction |
| Cells | 300 a chord; 600 from 0.35 to 1.25; 1200 from 0.55 to 0.90; 43 million in all |
| Time | 40 chords of travel, the last 25 read; 3 hours on one RTX 3080 (the public version is faster) |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Length of the separated flow, chords | 0.435 | 0.443 | +1.84 % | 10.0 % | agrees |
| Speed profiles at six places behind the edge, distance from the tunnel (root of the mean square), over the stream's speed | 0 | 0.0803 | +0.0803 | 0.0400 | **does not agree** |
| Length read in two halves of the time, percent apart | 0 % | 0.0371 % | +0.0371 % | 5.00 % | agrees |
| Flow leaves the wall at, chords | 0.665 | 0.665 | -0.000400 | for information |  |
| Flow returns at, chords | 1.10 | 1.11 | +0.00760 | for information |  |
| Pressure coefficient at the taps | see figure | see figure | 0.0218 (mean of 110 points) | for information |  |
| Greatest shear stress at 0.8 chord, times 1000 | 20.3 | 31.2 | +53.7 % | for information |  |
| Friction coefficient behind the hump, 1.15 to 1.6 chord, times 1000 | see figure | see figure | 0.927 (mean of 21 of 23 points) | for information |  |
<!-- end of results -->

Limits: written on 29 December 2026 before the first run of the hump. All three had to be met for a pass, so **by our own rule this is not a pass.**

![Pressure and friction along the wall](results/wall.png)

![The flow at one instant, the mean flow, and speed profiles](results/flow.png)

How other calculations of the same flow do, as published, and read by us in the same way as our own (there ours reads 0.084):

| | million cells | length | speed profiles off by |
|---|---|---|---|
| **this run** | 43 | **+1.8 %** | **0.084** |
| Uzun et al., every eddy resolved at the wall | 420 | -1.1 % | 0.074 |
| NASA, modelled at the wall, eddies outside (ZDES) | 11 | +5.1 % | 0.038 |
| NASA, lattice-Boltzmann | 105 | +7.1 % | 0.041 |
| PowerFLOW, lattice-Boltzmann | 149 | +10.3 % | 0.082 |
| NASA, steady method, two common turbulence models | | +39 %, +42 % | 0.065, 0.134 |

The same paper has two more runs that resolve eddies, with another switch between modelled and resolved flow (DDES). Their separated flow is 57 % too long, and 31 % with made-up eddies ahead. We did not read their speed profiles.

## What to keep in mind
- **The length depends on the cells at the edge, and it is not shown to have settled.** With 600 instead of 1200 cells a chord there it was 0.20 chord, not 0.46 (both read over 10 chords). In a box half as wide the same two meshes gave 0.36 and 0.57. A still finer mesh was not run.
- **The setting was found while watching this flow:** width, finer cells and damping changed over nine runs. The limits stayed.
- **Two errors pull the length in opposite directions:** the eddies mix half as strongly again as in the tunnel right behind the edge (31 against 20) and too weakly further back (22 against 27 at 1.1 chord). All runs in the table that resolve the eddies share the first one.
- The limit for the speed profiles, 0.040, was set from the steady results. Only one of the four published runs above with resolved eddies meets it. It was not changed after the fact.
- The layer that arrives at the edge has the tunnel's thickness, but twice its fluctuations near the wall, and the stream above it is 2.5 % slow.
- The tunnel has side walls. Part of the error in the profiles may come from them: PowerFLOW went from 0.082 to 0.043 when they were added.
- A shorter reading of a first run (10 chords) gave 0.461, 5.9 % too long.
- **Corrected on 2 January 2027.** This page said 4.5 % too short. That was read from the friction on the 300-cell mesh, also where finer cells lie over it. Now the friction comes from the finest cells at each place. The run itself is the same, and so are the verdicts.
- **Behind the hump the friction is much too low** (from 1.15 to 1.6 chord about half the tunnel's): the flow is back at the wall at the right place but recovers too slowly. On the crest it agrees.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and compared a sample of the reference values with their source. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
See [how to run](setup/how_to_run.md).
