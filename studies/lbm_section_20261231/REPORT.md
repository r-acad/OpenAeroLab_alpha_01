# The turbulence box on a stalled wing section: what came out (1 January 2027)

**Question.** Our standard solver (RANS) loses too little momentum over the rear of a stalled section, and its stall lift suffers from it. Does a box of resolved turbulence over the rear, fed by the standard solver, do better? Section NACA 4412 at 13.87 degrees, Reynolds number 1.52 million, against Coles and Wadcock's wind-tunnel profiles. Rules and stop were written before any run (`PLAN.md`).

**Answer: no, not in this form.** In the tunnel the air leaves the surface over the rear. In the box it stays attached to the tail.

| Rule | Limit | Box (`s250`) | Our RANS | NASA's RANS |
|---|---|---|---|---|
| T0 momentum thickness at 0.6753 | 7 % | -8.4 %, not met | -4.1 % | +6.8 % |
| T1 momentum thickness, last three stations | 9 % | +35.6 %, not met | -13.0 % | -13.8 % |
| T2 displacement thickness, the same | 10 % | -33.6 %, not met | -9.4 % | -4.1 % |
| T3 wall pressure from 0.5 to 1.0, mean square error | as RANS, 0.2365 | 0.322, not met | 0.2365 | |
| T4 two halves of the run agree | 5 points | 2.0, met | | |

17 million fine cells, 20 chords of travel, 28 minutes on an RTX 3080. Picture: `results/pictures/s250.png`.

## Why
- The layer enters the box as the surrounding flow prescribes it. Under the steep rise of pressure its eddies then grow too strong: shear 9.5 (thousandths of the stream's speed squared) at 0.6753 against 6.1 in the tunnel and 4.6 in our RANS. They carry fast air to the surface, and the flow does not leave it.
- It is not a loss or gain of momentum by the box (the balance closes to about 3 % of the shear), and on a flat plate its eddies have about the right strength.
- Tried in a short box on the processor, without effect on the excess: a further stress for the unresolved eddies (Zhou and Bae 2026), half the small-eddy constant, cells 1.5 times finer, made-up eddies of half the energy or half the size. Each was run once, and one repeat with another seed shows that such a short run scatters by about 1.8 in shear, so small gains could hide.
- How close the layer comes to leaving the wall depends on the strength of the made-up eddies at the inflow. That strength could be set so that the answer fits. It would then no longer be a prediction, so it was not done.

## What stays
- The box is useful where the place of separation is fixed by the shape, as on the wall-mounted hump (separated zone 2 % long by the friction on the finest cells, 3 % short by the stream at the wall, good to about 5 %; corrected on 2 January 2027 from "4.5 % short"; RANS about 40 % long), and for channels and flat plates.
- It is not fit to predict stall on a smooth wing section. The way back from the box to the standard solver (steps 3 and 4 of the coupling plan) is not built.
- For stall the standard solver with the optional stall correction remains the tool.

## What would reopen it
- Cells several times finer over the whole rear (published work asks for it where flow leaves a smooth wall), which needs a much larger card; or a published one-way box that gets smooth separation right at our cell sizes.
- Faults found and cured on the way are of use to every box: drains at the corners, the outflow's pressure, the start from the surrounding pressure, and patches that begin at the edge of another patch. Only the last of these four is in the public program (`solvers/turbulence_box`, since 1 January 2027); the other three are in this study's own copy of the box.
