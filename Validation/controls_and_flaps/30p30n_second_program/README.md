# 30P-30N beside CFL3D with nearly the same turbulence model

**In one sentence:** from 15 degrees up to the largest lift the low-speed solver gives 2 to 3 % less lift than CFL3D with nearly the same turbulence model, but between 0 and 10 degrees it gives 8 to 10 % less, and we do not know why.

## What is tested
Two programs that solve the same equations with the same turbulence model should give the same answer. Here both use the SST model, but perhaps not the same form of it: ours is the one of 2003; the source cites Menter's paper of 1994 and does not say which form CFL3D ran. How much the form adds was not tested. This is the counterweight to [the comparison with the wind tunnel](../30p30n_lift/README.md), where our lift agrees well: that alone does not show that our program solves its equations correctly.

## The reference
A calculation with CFL3D, NASA's program, by the authors of arXiv 2402.17332 (2024), turbulent everywhere, Mach 0.2. Their lift was read from a figure, so each value is uncertain by 0.03, about 1 %. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, turbulent from the nose of each part |
| Stream | Re 5.0 million, incompressible |
| Mesh | 151,811 cells |
| Runs | the same runs as in the comparison with the wind tunnel; eight angles, all settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift, 0 to 21 degrees, worst angle | see figure | see figure | -9.76 % (largest of 6 points) | 4.00 % | **does not agree** |
| Lift, 15 to 21 degrees, worst angle (part of the row above) | see figure | see figure | -3.01 % (largest of 3 points) | for information |  |
| Lift, 0 to 21 degrees, mean | see figure | see figure | 5.73 % (mean of 6 points) | for information |  |
| Largest lift | 4.21 | 4.09 | -2.78 % | 5.00 % | agrees |
| Angle of largest lift | 23.0 degrees | 21.0 degrees | -2.00 degrees | 3.00 degrees | agrees |
| Lift of the flap alone, 0 to 10 degrees, worst angle | see figure | see figure | -10.1 % (largest of 3 points) | for information |  |
| Lift of the flap alone, 15 to 25 degrees, worst angle | see figure | see figure | -3.30 % (largest of 5 points) | for information |  |
| Mesh check at 6 degrees: lift on 273,440 cells against 151,811 | 2.83 | 2.84 | +0.269 % | for information |  |
<!-- end of results -->

Limits: written down before the first mesh was made (lift within 4 % at six angles; largest lift within 5 % and 3 degrees).

![Lift of both programs and of the tunnel: whole section, and flap alone](results/lift.png)

## What to keep in mind
- **The limit for the lift is missed at 0, 6 and 10 degrees** (-9.1, -9.8 and -7.8 %) and met at 15, 18 and 21 degrees (-3.0, -2.2 and -2.6 %).
- **At the same low angles our flap carries too little.** Its lift alone is 8 to 10 % below CFL3D's from 0 to 10 degrees, and at most 3 % below it from 15 to 25. The tunnel's flap (second test) agrees with CFL3D's from 0 to 10 degrees within 2 %. At just these angles our flow leaves the flap early, at 0.73 to 0.81 of its chord; from 15 degrees it stays on. The flap alone makes up 0.04 to 0.05 of the 0.22 to 0.31 in lift that we lack; the rest is on the other two parts. The source does not say where CFL3D's flow leaves the flap.
- About 2 % of the difference belongs to the Mach number: ours is incompressible.
- At low angles one tunnel test lies on our curve and a second one, 0.1 higher, between the two programs. The tunnel therefore does not say that CFL3D is right there.
- We do not know the mesh check of the other calculation for this section. Ours covers two angles: 0.3 % more lift on a mesh 1.8 times larger, so the mesh does not explain 8 to 10 %.
- An independent reviewer recomputed this comparison from the raw results.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
As in [the comparison with the wind tunnel](../30p30n_lift/README.md#repeat-it); the runs are the same.
