# How far away the far boundary must be, and the vortex placed on it

**In one sentence:** with the far boundary 30 chords away on every side, as in the program's free-air runs of plain sections, lift and drag are within 0.2 % of those in a region twice as large; the vortex put on that boundary has the strength and the sign that theory asks for. Without it, which is not how the program runs, regions of 20 and 10 chords miss 8 and 37 % of the circulation.

## What is tested
A wing section in free air is computed in a region of finite size. A lifting section turns the air far away from it, as a vortex does. So the solver does not put a plain uniform stream on the far boundary; it adds the velocity of a vortex at a quarter of the chord, as strong as the lift demands. Two questions: how much does the size of the region change the loads, and is the vortex right?

## The reference
For the size: the same solver in a region 120 chords wide and high. For the vortex: the theorem of Kutta and Joukowski, by which the circulation round the section is half the lift coefficient (chord and stream equal to 1), read from the computed flow on circles round the section. Five checks of single steps have exact answers. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, march in time until nothing changes |
| Main flow | NACA 0012, 8 degrees, Re 1000, laminar |
| Regions | 10, 20, 60 and 120 chords wide and high, each without and with the vortex |
| Meshes | 18,432 cells in every region, 192 round the section, first row 0.001 chords |
| Second flow | NACA 0012, 10 degrees, Re 6 million, SST, regions of 60 and 120 chords, with the vortex |
| Runs | main flow: 1 January 2027, on the processor, all settled; second flow: 28 October 2026, on a graphics card, settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Turbulent, 10 degrees, normal region of 60 chords with the vortex, against 120: lift | 1.07 | 1.07 | +0.00422 % | 1.00 % | agrees |
| The same: drag | 0.0125 | 0.0125 | +0.0463 % | 2.00 % | agrees |
| Laminar, region of 60 chords, vortex at its boundary: lift | 0.319 | 0.320 | +0.165 % | 1.00 % | agrees |
| Laminar, region of 60 chords, vortex at its boundary: drag | 0.140 | 0.140 | +0.0524 % | 2.00 % | agrees |
| Laminar, region of 60 chords, vortex at its boundary: moment | 0.0171 | 0.0172 | +1.72e-05 | 0.00200 | agrees |
| Laminar, region of 60 chords, uniform stream at its boundary: lift | 0.319 | 0.320 | +0.110 % | for information |  |
| Laminar, region of 60 chords, uniform stream at its boundary: drag | 0.140 | 0.140 | +0.0652 % | for information |  |
| Laminar, region of 60 chords, uniform stream at its boundary: moment | 0.0171 | 0.0172 | +6.70e-06 | for information |  |
| Laminar, region of 20 chords, vortex at its boundary: lift | 0.319 | 0.322 | +0.830 % | for information |  |
| Laminar, region of 20 chords, vortex at its boundary: drag | 0.140 | 0.140 | +0.447 % | for information |  |
| Laminar, region of 20 chords, uniform stream at its boundary: lift | 0.319 | 0.322 | +0.675 % | for information |  |
| Laminar, region of 20 chords, uniform stream at its boundary: drag | 0.140 | 0.140 | +0.489 % | for information |  |
| Laminar, region of 10 chords, vortex at its boundary: lift | 0.319 | 0.327 | +2.21 % | for information |  |
| Laminar, region of 10 chords, vortex at its boundary: drag | 0.140 | 0.141 | +1.37 % | for information |  |
| Laminar, region of 10 chords, uniform stream at its boundary: lift | 0.319 | 0.326 | +1.93 % | for information |  |
| Laminar, region of 10 chords, uniform stream at its boundary: drag | 0.140 | 0.142 | +1.47 % | for information |  |
| Laminar, region of 60 chords, vortex: circulation of the flow over half the lift | see figure | see figure | 1.17 % (mean of 3 points) | for information |  |
| Laminar, region of 60 chords, uniform stream: circulation of the flow over half the lift | see figure | see figure | 0.555 % (mean of 3 points) | for information |  |
| Laminar, region of 20 chords, vortex: circulation of the flow over half the lift | see figure | see figure | 2.08 % (mean of 3 points) | 5.00 % | agrees |
| Laminar, region of 20 chords, uniform stream: circulation of the flow over half the lift | see figure | see figure | 8.20 % (mean of 3 points) | 5.00 % | **does not agree** |
| Laminar, region of 10 chords, vortex: circulation of the flow over half the lift | see figure | see figure | 2.35 % (mean of 3 points) | 5.00 % | agrees |
| Laminar, region of 10 chords, uniform stream: circulation of the flow over half the lift | see figure | see figure | 37.2 % (mean of 3 points) | 5.00 % | **does not agree** |
| Velocity of the vortex against its formula, largest error | 0 | 2.17e-19 | +2.17e-19 | 1.00e-12 | agrees |
| Circulation of the vortex on a circle | 0.370 | 0.370 | -1.50e-14 | 1.00e-12 | agrees |
| Force of a pressure rising along x on the section | -0.0565 | -0.0565 | 0 | 1.00e-12 | agrees |
| Force of a pressure falling along y | 0.0888 | 0.0888 | -9.71e-17 | 1.00e-12 | agrees |
| Largest change of a uniform stream in five steps | 0 | 0 | 0 | 1.00e-12 | agrees |
<!-- end of results -->

Limits: the common ones for a comparison with the same program ([list](../../README.md)); for the exact checks 1e-12. The program does not use regions of 10 and 20 chords, so their loads are not judged. Their circulation is, because only there a missing vortex shows: at 60 chords the judged rows would pass without the vortex as well. This limit, 5 %, was set on 2 January 2027, after the runs. The two rows that miss it are those with a uniform stream on the boundary. They say nothing against the program, which uses the vortex; they show what the vortex is needed for.

![Circulation of the computed flow round the section, over the value that the lift demands](results/circulation.png)

## What to keep in mind
- **In the laminar flow the vortex does not bring the lift of a small region closer to the large one.** In 10 chords the lift is +1.93 % without and +2.21 % with it. We put this down to the wake: at this low Reynolds number the drag is 0.14, and the wide wake blocks a small region and raises the lift, while the missing circulation lowers it. The vortex removes only the second error. This explanation was not tested by itself.
- **What shows that the vortex is right is the circulation.** Four chords from the section, in the region of 10 chords, the flow has 0.4 of the circulation it should have with a uniform stream on the boundary, and 0.94 with the vortex. That circle alone is 5.6 % off; the table gives the mean of the circles at 2, 3 and 4 chords. In October 2026 a reviewer ran the vortex with the wrong sign on purpose: -0.15 ([table](results/october.csv)).
- In 60 chords the vortex changes the lift by 0.06 %. There it hardly matters.
- The 0.2 % is measured against a region of 120 chords, which has an error of its own. In the laminar flow the lift error falls about like one over the width. On that line 120 chords is still 0.16 % and 60 chords about 0.3 % away from open air (our estimate).
- The regions have the same number of cells, so the cells far from the section are larger in a larger region. The differences contain this; nothing was repeated on a finer mesh. In the turbulent pair the mesh near the section differs a little too.
- The circulation is added up from the nearest cells, not interpolated. In the regions of 60 and 120 chords it lies up to 3.3 % beside the theory with and without the vortex, so a few percent is what this reading can show.
- The exact checks are of single steps: the vortex's formula, its circulation, the force of a pressure that grows in a straight line, and a uniform stream that must stay as it is.
- The solver of October 2026 gave the same picture ([table](results/october.csv)). The far boundary was reviewed independently then.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and read the set-up. On 2 January 2027 a second one worked out the circulation again and asked for the limit on it. The corrections were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on the processor, about an hour for all nine parts; each can also be asked for by its name (see the head of the file):

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/far_field_vortex/setup/run_far_field.jl my_results
```

The turbulent pair was made with an internal script; the region of 120 chords is not a setting of the app.
