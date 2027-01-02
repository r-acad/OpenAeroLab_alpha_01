# Turbulent layer on a flat plate: friction behind a made-up inflow

**In one sentence:** a turbulent layer that enters the turbulence box with the right friction still has it one chord later, 3 to 7 % too high and inside the limit of 10 %, so the made-up eddies do not spoil it; but with 30 cells in the layer its eddies carry too little shear stress.

## What is tested
A box that resolves the large eddies needs turbulence at its inflow. Ours is made up: eddies of chosen size and strength on a given mean speed, which is built to have the friction of the law below. They need some distance to become real turbulence. The question is whether the layer is a proper one where a body would stand, one chord further on.

## The reference
The friction law of flat plates by Nagib, Chauhan and Monkewitz (2007), at the momentum thickness our own layer has at each place. The shear stress of a real layer at 0.3 of its thickness, 0.846 of the friction, is our own calculation from the balance of momentum. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | turbulence box: large eddies resolved, WALE model for the small ones, friction from a wall law read 3.5 cells above the wall |
| Stream | Reynolds number 936,000 a chord; layer 0.1 chord thick at the inflow, Reynolds number of its momentum thickness 9,147 there and 9,900 to 10,500 near one chord |
| Box | 1.75 chords long, 0.2 wide (repeats sideways), 0.3 high, upper wall without friction |
| Cells | 200, 300 and 400 a chord, that is 20, 30 and 40 in the layer; 3 to 7 million in all |
| Time | 16 chords of travel, read from the fourth on; 3 to 5 minutes on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Friction over the law, 0.95 to 1.10 chord behind the inflow, 400 cells, default setting | see figure | see figure | +4.33 % (largest of 4 points) | 10.0 % | agrees |
| The same, 300 cells | see figure | see figure | +3.80 % (largest of 4 points) | 10.0 % | agrees |
| The same, 400 cells, the setting used over NASA's hump | see figure | see figure | +6.71 % (largest of 4 points) | 10.0 % | agrees |
| Shear stress of the eddies at 0.3 of the layer over the friction, distance from 1, 400 cells, default setting | see figure | see figure | -0.133 (largest of 4 points) | 0.200 | agrees |
| The same, 300 cells | see figure | see figure | -0.260 (largest of 4 points) | 0.200 | **does not agree** |
| The same, 400 cells, the setting used over NASA's hump | see figure | see figure | -0.0815 (largest of 4 points) | 0.200 | agrees |
| Friction over the law, anywhere on the plate, all runs | see figure | see figure | +8.13 % (largest of 256 points) | for information |  |
| Shear stress at 0.3 of the layer against the value from the balance of momentum, 0.95 to 1.10 chord, 400 cells, default setting | see figure | see figure | +0.0280 (largest of 4 points) | for information |  |
| The same, 200 cells, the setting used over the hump (December 2026) | see figure | see figure | -0.153 (largest of 4 points) | for information |  |
<!-- end of results -->

Limits: written on 29 December 2026, before the first run of the plate. The stress was to lie between 0.80 and 1.20 of the friction.

![Friction along the plate and shear stress in the layer](results/plate.png)

## What to keep in mind
- **The law that judges the friction is also the recipe of the inflow.** The mean speed given at the inflow is built so that its friction is the law's. One chord is only ten thicknesses of the layer, and a layer that did not change at all would pass: it would read 0.4 % (400 cells) to 1.3 % (200 cells) above the law. So this case shows that the made-up eddies do not spoil a right layer. It does not show that the box would find the right friction from a wrong start.
- **The limit for the stress was badly chosen.** We worked out only afterwards that a real layer carries 0.846 there, so the limit leaves 0.05 below the true value and 0.35 above it. It was not changed.
- Until 2 January 2027 this page gave 0.823 for a real layer. That belongs to 0.3 of the thickness the layer is built with; our stress is read at 0.3 of the thickness where the speed reaches 99 %, which is 0.909 of the other.
- The stress we read is that of the resolved eddies only. The part of the eddy model is not in it, while 0.846 is the whole stress.
- **The eddies' stress has not settled with the cells:** at 0.3 of the layer it is about 0.7 of the friction with 200 cells a chord, 0.74 to 0.78 with 300 and 0.87 with 400; the value of a real layer is 0.846. With the setting used over the hump it is 0.92 to 0.96, too high. A body that needs the right eddies needs at least 40 cells in the layer ahead of it.
- The runs with 300 and 400 cells are the public version's. The same three had been made in December 2026 with an earlier version and a third of the reading time: the friction was the same within 0.6 %, the stress within 0.06. The run with 200 cells is from December only. The December runs of the hump's setting lack one of its three switches (`law=1`), which moves the friction of a plate by less than 1 %. All are in `results/`.
- The friction comes from a wall law, not from the resolved flow. It is right if the speed 3.5 cells above the wall is right, and that speed is given at the inflow. The case shows that it stays right.
- The first 0.3 chord behind the inflow is no turbulence yet: the stress there runs from -0.7 to 1.7 times the friction. Keep bodies at least one chord away.
- From 0.15 chord behind the inflow on all runs lie above the law, by 1 to 8 %. Oil-film measurements, on which the law rests, are good to about 1.5 %.
- The law is taken from a later paper that reproduces it; we have not read the original.
- **Review:** on 2 January 2027 an independent reviewer traced the numbers of this page to their source and read the raw results again. After it the page says that the law is also the inflow's recipe, and the stress of a real layer was corrected from 0.823 to 0.846. The changes have not been reviewed again.

## Repeat it
See [`setup/how_to_run.md`](setup/how_to_run.md): one line for the run and one for the reading, on a card.
