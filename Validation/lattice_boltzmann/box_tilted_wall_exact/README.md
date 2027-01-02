# Walls at any angle to the grid: uniform stream and linear shear

**In one sentence:** the turbulence box cuts a wall through its cells at any angle and place without disturbing a uniform stream (change 1e-13) and without losing mass or momentum; a linear shear is kept to about a thousandth of the speed's rise over one cell.

## What is tested
An aeroplane's or a wing's surface never follows the grid. A wall treatment that is right only on flat walls gives drag and speed errors of tens of percent on tilted ones. Two flows with an exact solution show what the wall itself does, without any turbulence model.

## The reference
Exact solutions: a uniform stream along a wall without friction does not change; between two walls that pull in opposite directions the speed grows linearly. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | turbulence box; every cut cell counts with its true fluid volume, every wall piece hands back what it receives |
| Stream | (a) 0.08 cells a step, no friction, 1000 steps; (b) shear flow, 4000 steps, until steady |
| Cells | 20 and 12 between the walls; smallest cut cell 0.0008 of a cell |
| Runs | 12 each: tangents of the angle 0, 1/4, 1/2, 1, the wall at three places inside a cell; processor, double precision |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Uniform stream along the wall: largest change, share of the stream | see figure | see figure | +1.10e-13 (largest of 12 points) | 1.00e-06 | agrees |
| Volume of the cut cells over the exact one | see figure | see figure | 0 (largest of 12 points) | for information |  |
| Mass gained or lost in a disturbed flow, share of the total | see figure | see figure | -2.20e-16 (largest of 12 points) | for information |  |
| Momentum not explained by force and friction, share of the friction | see figure | see figure | -2.10e-12 (largest of 12 points) | for information |  |
| Linear shear: largest error at the wall, in the speed's rise over one cell | see figure | see figure | +0.00140 (largest of 12 points) | for information |  |
| The same beyond three cells from the wall | see figure | see figure | +0.000130 (largest of 12 points) | for information |  |
| Linear shear with the earlier wall, largest error | see figure | see figure | +0.110 (largest of 12 points) | for information |  |
<!-- end of results -->

Limits: that of the uniform stream was written before the run. For the other rows none was written and none of the folder's common limits fits, so they are information.

![Errors of both flows](results/errors.png)

## What to keep in mind
- **The stored numbers are from version 25 of the box, of 28 December 2026.** The collision was changed after that. On 2 January 2027 the reviewer ran ten of the 24 cases again with the public version. The uniform stream changed by 9e-14 at most (four cases). The largest error of the linear shear was 0.0014 at 14 degrees, as stored, and 0.00019 to 0.00026 at 45 degrees, where 0.00020 to 0.00027 is stored.
- These flows are smooth and have no boundary layer. That the friction law above the wall is right is a different question; see the channel cases.
- The linear shear is not exact on tilted walls: the largest error, at 14 degrees, is 0.0014 of the speed's rise over a cell, next to the wall.
- "Earlier wall" is the form used before: errors up to 0.11 of the rise over a cell. It is shown because some old runs in the public study folder were made with it.
- In single precision, used on the graphics card, sums round by about 1e-9 a step.
- No check with other cell sizes for the linear shear.
- **Review:** on 2 January 2027 an independent reviewer traced the numbers of this page to their source. After it the statement on the version was corrected, which had said that the public version differs in remarks only. The changes have not been reviewed again.

## Repeat it
See [how to run](setup/how_to_run.md): two programs, a few minutes on a processor.
