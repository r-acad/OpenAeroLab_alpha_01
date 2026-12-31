# A lattice-Boltzmann box for the separating rear of a section: step 1, a wall treatment that works

User, 28 December 2026, about 14:56: "yes, start step 1 when the stall runs finish". Background and the four steps: `../drag_deficit_20261228/LBM_COUPLING_ASSESSMENT.md`. Approved: step 1 only.
Card runs start after `chain_l6.sh`, `chain_drag.sh` and `chain_unsteady.sh` have ended. Before that: code, and checks on the processor.

## What is built
A solver for one box of equal cells (`box.jl`): D3Q19, single precision, the collision and subgrid models of our processor solver (`src/octree_q19`, recursive regularised, WALE and others), written for the graphics card with two kernels, one for the cells away from the wall and one for the list of wall cells. Reason: the box of the coupling needs one cell size only, and the existing card solver (levels, 27 directions, about 0.63 kB a cell, 116 million updates a second) carries much that a box does not use.

## The wall step, candidates
Every wall cell first takes back its populations as from a wall at rest (mass kept). The wall law (Reichardt) gives the friction from the speed sampled some cells out.
- `noslip`: nothing more. The comparison.
- `slip`: the wall slides so that the links take exactly the law's friction (the published "inverse momentum exchange"; my second variant of 14 November, which sampled at the second cell and overshot).
- `force`: the wall stays at rest and the cell is given back, as a force along the wall, what the links took beyond the law's friction; the stress inside the cell is set from the law. No matrix to solve, so it is meant for walls tilted against the lattice, where `slip` broke down in November.

## Rules, written before any run (28 December, 15:01)
Reference: Lee and Moser 2015, friction Reynolds number 1991, `reference/`: bulk speed 21.79, centre 24.40 friction velocities.
- **B1, checks of the build:** collision equal to the processor solver's to the last bit; laminar channel exact to 0.5 %; mass kept to 1e-6 over 10,000 steps (amended 15:08, before any channel run: exact in double precision; in single precision the sums round by about 1e-9 a step, which is allowed); friction taken by the wall equal to the law's within 0.1 %.
- **C1, flat walls, 20 cells per half-width:** bulk speed within 5 % of 21.79 (20.70 to 22.88), mean friction within 2 % of the driving force, bulk speed steady (last two quarters of the averaging time within 1 %).
- **C2, the same with 40 cells per half-width.** Same limits: the answer must not depend on the cells.
- **C3, the same channel tilted against the lattice** (slope 1 in 4, 20 cells). Same limits. An airfoil's wall is never along the lattice, so a treatment that passes C1 and C2 only is not enough for step 3.
- **Step 1 is passed when one and the same setting passes C1, C2 and C3.** To the user I named the 5 % on the channel; C2 and C3 are my additions and are reported separately.
- **Stop:** three days of work without a pass (31 December, 15:00), then report to the user.
- Also read, no limit: the profile against the reference at 0.1, 0.2, 0.3, 0.5, 0.75 of the half-width, the fluctuations, the speed of the solver in updates a second.

## Log
**28 December, 15:33, screening 1 (processor, 20 cells, 64 x 40 cells in plan, 24 units of time, last 12 read; code v1). Four of twelve runs, then stopped:**
| run | bulk speed | friction | profile minus reference at 0.1, 0.2, 0.3, 0.5, 0.75 |
|---|---|---|---|
| `flat_noslip` | 12.52 (-42.5 %) | 1.029 | -11.5 -8.9 -8.7 -8.7 -9.0 |
| `flat_force` | 21.60 (-0.9 %) | 0.974 | -4.5 +1.7 +1.9 +1.3 +0.8 |
| `flat_slip` | see `results/channel/flat_slip.toml` | | |
| `tilt_force` (1 in 4) | 20.82 (-4.5 %), falling | 1.036 | +1.6 +0.2 -0.4 -1.3 -2.0 |

The bulk speed is inside the limit, but by cancellation: next to the wall the first cell stands at -2.1 and the second at 8.5 friction speeds (reference 14.8 and 17.4), and the rest is 1 to 2 too fast. `slip` is unstable on the tilted wall (test B1), as in November; `force` is stable. Two causes, both derived before being changed:
1. **No viscosity between the first cells.** The eddies that carry the friction are smaller than the cells there, and WALE gives nothing in plain shear, so the speed difference between cells 1 and 3 grows until something else carries it. Change: Prandtl's mixing length 0.4 d in the cells next to the wall, faded out over a height of `mix` cells (0.4 d exp(-(d/mix)^2)); hybrid forms of this kind are known from atmospheric flow (Senocak, Ackerman, Kirkpatrick, Stevens, Mansour 2007, Boundary-Layer Meteorology 124, 405-424: mixing length near the surface blended into a subgrid model gave the closest logarithmic profile of three near-surface models; read in the abstract, my fading function is my own). A 2026 preprint on walls that cut through the cells (arXiv 2607.07443, seen in a search result only) names the same cause: too little mixing across the wall layer.
2. **The law's slope at the cell's centre is not the slope the lattice needs.** The lattice makes the speed difference between two neighbours equal to the mean of their two slopes, stiffly. With the point slope (1/d, very steep for cells close to the wall) the first cell is pushed back, on tilted walls each by a different amount: the staircase noise. Change: the slope s with (s + the law's slope one cell out)/2 = the law's speed difference over that cell.
**28 December, 15:48, screening 2 (code v3 with both changes, 10 units, last 5 read, so interim):**
| run | bulk speed | friction | first five cells (reference 14.8 17.4 18.7 19.6 20.3; tilted 14.7 17.3 18.6 19.5 20.3) | profile minus reference at 0.1, 0.2, 0.3, 0.5, 0.75 |
|---|---|---|---|---|
| flat, mix 0 | +0.5 % | 0.981 | 0.0 9.6 18.7 20.9 22.4 | -4.0 +1.7 +2.0 +1.6 +1.0 |
| flat, mix 1 | +5.7 %, rising | 0.868 | 3.5 10.3 17.5 21.3 23.0 | -4.2 +2.2 +3.2 +2.8 +2.2 |
| flat, mix 2 | +4.5 % | 0.950 | 12.0 16.7 18.7 20.7 21.7 | -0.4 +1.2 +1.5 +1.5 +1.1 |
| flat, mix 3 | +3.2 % | 0.986 | 13.2 17.9 19.1 20.3 21.3 | +0.4 +0.8 +1.2 +1.0 +0.5 |
| tilted 1 in 4, mix 0 | -0.5 % | 1.052 | 11.6 17.6 19.6 21.1 21.5 | +0.5 +1.3 +0.8 0.0 -0.8 |
| tilted 1 in 4, mix 2 | -0.4 % | 1.027 | 12.0 18.0 19.4 20.5 21.0 | +0.6 +0.8 +0.4 -0.1 -0.5 |

Both changes do what they were made for. Screening 3 (code v4: other wall slopes): mix 3 and 4, sampling at 3.5 cells, walls at 14, 27 and 45 degrees. The 27 and 45 degree walls are added as **C4, read beside the rules, no limit**: an airfoil's rear side meets the cells at such angles.
**28 December, 16:01, screening 3 (code v4, 10 units, last 5 read, interim):**
| run | bulk speed | friction | profile minus reference at 0.1, 0.2, 0.3, 0.5, 0.75 |
|---|---|---|---|
| flat, mix 3, sample 3.5 | +2.9 % | 0.998 | +0.1 +0.7 +1.1 +0.9 +0.6 |
| flat, mix 4, sample 2.5 | +3.3 % | 0.987 | +0.5 +0.5 +0.9 +1.0 +0.7 |
| 14 degrees, mix 3, sample 2.5 | -0.5 % | 1.046 | +1.0 +0.7 +0.5 -0.1 -0.7 |
| 14 degrees, mix 3, sample 3.5 | -0.3 % | 1.022 | +0.8 +0.6 +0.7 +0.1 -0.7 |
| 27 degrees, mix 3, sample 2.5 | +0.7 % | 0.983 | -0.1 +0.5 +0.9 +0.6 -0.1 |
| 45 degrees, mix 3, sample 2.5 | +3.9 % | 0.960 | 0.0 +0.5 +1.3 +1.0 +0.6 |

To look at: on the 45 degree wall the motion across the channel is about twice the reference (2.1 against 1.0 friction speeds at 0.28).

## The deciding runs, setting fixed 28 December, 16:02, before they start
`wall=force mix=3 sample=3.5 sgs=wale csgs=0.5 sigma=1`, code v4, nothing else changed. Plan 6.4 by 3.2 half-widths, 40 units of time, the last 24 read (`screen4.txt`: C1, C3 and the C4 walls, 20 cells); then C2 with 40 cells, plan 3.2 by 2, 30 units, the last 16 read (`screen5.txt`). Rules as at the top. Expected: C1 +3 %, C2 +2 %, C3 within 1 %, friction within 2 % in all three.

## Deciding runs read so far (written 28 December, 18:17)
| run | bulk speed | quarters | friction | profile minus reference at 0.1, 0.2, 0.3, 0.5, 0.75 | rule |
|---|---|---|---|---|---|
| C1 flat, 20 cells | 22.73 (+4.3 %) | 22.66 22.72 22.77 22.79 | 0.997 | +0.01 +0.69 +1.40 +1.39 +1.01 | PASS, close to the limit |
| C3 tilted 1 in 4, 20 cells | 21.51 (-1.3 %) | 21.60 21.48 21.47 21.48 | 1.008 | +0.66 +0.47 +0.45 -0.15 -0.94 | PASS |
| C4 27 degrees (no limit) | 21.77 (-0.1 %) | | 1.006 | +0.05 +0.49 +0.76 +0.33 -0.32 | would pass |
| C4 45 degrees (no limit) | 22.79 (+4.6 %) | | 0.975 | | would NOT pass: friction 2.5 % off |
C2 (flat, 40 cells) decides; started 18:15, about 1.5 hours. The flat wall and the walls at an angle differ by up to 6 % in bulk speed with the same setting, so the answer still depends on how the wall lies in the grid.

## The pass of the tilted channel was not real (written 28 December, 18:31)
The picture of the flow (`results/channel_20.png`) shows it: on the tilted wall the slow layer lies on one side only. `sides.jl` reads the two walls apart in the last field of each run (a mean over about 8,000 cells at each distance):
| run | speed 2 to 3 cells from the lower wall (the stream climbs the stairs) | from the upper wall (it descends) |
|---|---|---|
| C1 flat | 18.86 | 18.52 |
| C3 tilted 1 in 4 | 17.21 | 21.41 |
| C4 27 degrees | 16.72 | 21.78 |
| C4 45 degrees | 19.07 | 18.34, with a layered cross-flow of up to 1.5 friction speeds |
The two walls of a channel are alike, so C3's -1.3 % is the mean of two wrong walls. **C3 is withdrawn as a pass; my rule read only the mean and could not see it.** C2 (40 cells, flat) was stopped after 4 minutes and the two card runs were withdrawn before they started: the wall treatment changes.

**Cause** (`plug.jl`: a uniform stream along walls without friction; exact: nothing changes). The treatment "force" slows the wall cell by 27 % on a flat wall and by 36 to 58 % on tilted ones, and speeds up the cells above by up to 18 %, differently on the two sides (4.6 against -1.8 % in the second cell at 14 degrees). Turning the stream round swaps the sides exactly, so it is no slip in the code: links reflected at a wall at rest take momentum a stream along the wall does not lose, and a force in the cell does not put it back where it was taken.

**New treatment "ghost"** (`box.jl`, kernel `ghost!`): what arrives from the solid side is made as in a fluid of the cell's density, with the cell's speed carried on at the law's slope and the law's friction as its stress. The links' areas along the normal add up to the wall's area exactly, without scaling. Uniform stream: kept to rounding at 0, 27 and 45 degrees from the start; at 14 degrees it grew unstable from rounding until (1) each cell keeps its mass apart from what a stream along the wall carries through the stair's faces, (2) the normal speed of the carried-on fluid does not turn round. Stable at slopes 0, .1, .25, .5, .75, 1 over 1,000 steps at viscosity 1e-4 with a disturbance of 1e-4: **A** exact friction, stress in the wall cell rebuilt (`GHOST=1,1,1,0 sw=0`); **B** no correcting force, stress measured (`GHOST=1,0,1,0 sw=1`). Exact friction with measured stress is unstable at every slope.

**Amendment to the rules, written before any result with the new treatment was read (the screening runs had started a minute earlier, with the new limit already in `channel.jl`):** a run passes only if, besides the old limits, the mean speeds at the two walls differ by less than 1 friction speed between 0.1 and 0.5 of the half-width (`walls_apart`), and the uniform stream is kept to 1e-6 at slopes 0, 0.25, 0.5 and 1. The walls at 27 and 45 degrees get the same limits as C3 from now on. Stop date unchanged: 31 December, 15:00.
Screening now: `screen6.txt` (A), `screen7.txt` (B), flat and 1 in 4, 10 units, last 5 read; code `results/code_v5`.

## The ghost wall on tilted walls (written 28 December, 18:59)
Channel, 10 units (`screen8.txt`, `screen9.txt`, code v6): flat, exact friction (A): **+3.0 %, friction 0.994, walls 0.55 apart, PASS**, first cell on the reference (14.66 against 14.80); flat, measured stress (B): +2.5 %, friction 0.931. Tilted 1 in 4: both blew up (0.65 and 9.9 units). Then short trials in a small box (1.6 by 1 half-widths, 4 units, 2 read: only to choose, too small to judge):
1. **What the stair's faces let through was wrong.** Fluid of a stream along a tilted wall crosses the faces: out by slow cells in front of a riser, in by faster ones over the treads. With each cell's own speed this does not cancel: mass blows from the wall the stream climbs and is sucked at the other, and momentum of up to 20 times the friction comes in or goes out. Walls apart by 15 to 20 friction speeds, or blow-up. With the cell's speed set from the law (wall "law", as in industrial codes) it is stable, but the walls still differ by 3 to 11.
2. One common speed for the faces (the law's at half a cell): apart by 1 to 2.5. The same for the momentum, and the pressure of the sampling point for the faces: apart by 0.5 to 1.7, but 8 to 17 % of the friction still unaccounted for, because values sampled at one height keep a trace of the stairs. A limit on the correcting force hid it (one trial passed); not kept.
3. **Kept: each face passes the cell's own stream and pressure, and what a stretch of wall of 8 cells to each side passes in all, beyond its mean stream, is taken back over that stretch** (`GHOST=1,1,1,0,.5,1e9,.5,0,0,1`; no number tuned to the channel). Uniform stream kept at slopes 0 to 1; stable in turbulence at 0, 14, 27, 45 degrees; momentum adds up (friction less than 1 where the flow still speeds up, by the right amount). Small box: +2.7, +3.3, +4.3, +4.1 %.
Screening in the usual box: `screen10.txt` (four angles), `screen11.txt` (14 degrees with the law's slope at the cell's own distance), code `results/code_v7`.

## Four angles with the ghost wall, and what is missing (written 28 December, 19:31)
Usual box, 20 cells, 10 units with the last 5 read (k: `screen10.txt`, code v7) or 8 with the last 4 (m: `screen12.txt`, code v8, the same wall):
| run | bulk speed | friction | walls apart | rule |
|---|---|---|---|---|
| k flat, mix 3 | +1.1 % (falling) | 1.061 | 0.54 | no: friction, still settling |
| k 14 degrees, mix 3 | +3.0 % | 0.994 | 0.39 | PASS |
| k 27 degrees, mix 3 | +6.6 % (rising) | 0.955 | 0.71 | no |
| k 45 degrees, mix 3 | +6.2 % (rising) | 0.885 | 0.24 | no |
| m flat, mix 4.5 | +1.6 % | 1.036 | 0.60 | no: friction |
| m 14 degrees, mix 4.5 | +3.4 % | 1.012 | 1.02 | no: walls |
| m 27 degrees, mix 4.5 | +6.0 % (rising) | 0.946 | 0.78 | no |
| m 45 degrees, mix 4.5 | +5.5 % (rising) | 0.877 | 0.31 | no |
| m 45 degrees, mix 6 | +4.8 % (rising) | 0.899 | 0.03 | no |
The walls agree now and nothing blows up. What is left: **near a steep stair wall the eddies are too weak.** Friction carried by eddies 2.5 cells from the wall, of 0.88 needed: flat 0.47, 14 degrees 0.29, 27 degrees 0.08, 45 degrees 0.10 (mix 3). A longer reach of the near-wall model (mix 4.5, 6) weakens them further and makes up for only 1 to 1.5 % of the bulk speed.
Tried and dropped: letting the normal speed fall to nothing at the true wall instead of at the stair's face (small box, trials R1 to R6, two more numbers in `GHOST`): bulk unchanged at 27 and 45 degrees, at 14 degrees the walls moved apart to 1.3 to 1.5; default stays off.

**A candidate cause away from the wall** (`damping.jl`, `damping27.jl`: one wave of a uniform stream of 17.5 friction speeds through the solver's own collision, no wall, no eddy model). The scheme damps short eddies by an amount that depends on their direction in the grid. Extra viscosity, friction speeds times cell, eddy waves at 45 degrees to the stream: 6 cells long 0.003 (flat), 0.019 (14), 0.049 (27), 0.116 (45 degrees); 4 cells long 0.017, 0.114, 0.281, 0.667. The near-wall model gives about 0.1 to 0.25 there. It halves when the friction speed on the grid doubles. 27 directions with the same kind of collision: about 0.18 at every angle for 6 cells, so equal in all directions but as strong as the worst case of 19; no cure by itself.
Test under way (`screen14.txt`): the same walls with the friction speed on the grid at 0.008 (half the damping) and at 0.002 for 45 degrees (twice). Expected if the scheme is the cause: at 45 degrees the eddies' share rises clearly and the bulk speed falls with 0.008, and the opposite with 0.002. If neither moves, the wall is the cause. `screen13.txt`: the same without the eddy model (WALE), fields saved for `split.jl`.

## Search for what weakens the eddies at steep walls (28 December, 19:31 to 20:15)
All in the usual box, 20 cells, 7 units with the last 4 read, mix 3 unless said. "Eddies": friction carried by eddies at about 2.5 cells from the wall, of 0.88 needed.
| test | runs | flat | 27 degrees | 45 degrees | says |
|---|---|---|---|---|---|
| reference | s | 0.49 | 0.08 | 0.09 | |
| no eddy model (WALE off) | s_none | bulk 22.16 against 22.19 | | bulk 22.85 against 22.87 | not the eddy model |
| friction speed on the grid 0.008, half the scheme's damping | v8 | 0.52 | 0.09 | 0.10 | not the scheme |
| the same 0.002, twice the damping | v2 | | | 0.08 | not the scheme |
| stream along the stairs instead of climbing them | al | | 0.20 | 0.01 | not the passage through the stair's faces |
| wall half a cell lower at 45 degrees | of | | | 0.12 | small |
| wall cell with half the viscosity (13th number of `GHOST`) | n1 | 0.44 | 0.09 | 0.12 | small |
| what comes from the solid side made from the state one link back along the wall (14th number) | b1 | | blew up | blew up along the stairs; ran away climbing | unusable: momentum comes in |
- **The scheme is cleared twice over:** `damping_all.jl`, waves in all directions: the mean damping is the same at every angle (0.15 friction speeds times cell for 5 cells, 0.036 for 7). The forty-fold difference reported at 19:31 holds only for waves lying flat along the wall. A gentler collision (`damping_keep.jl`: keep -0.9 of the even rest) cuts it eight times and is stable in the linear check; tried in the box, never finished (an 18-fold slowdown by a boxed name), removed again because it answers no question here.
- `split.jl` (who carries the friction, one instant): at 45 degrees the near-wall mixing length carries 0.63 at 2.5 cells against 0.46 on the flat wall; WALE 0.01 or less everywhere.
- Hand calculation corrected: the push along the wall missing in the wall cells is 1/6 of a cell on average at every angle (`missing.jl`), not twice as much at 45 degrees; only the first layer lacks 1/3 there.
Now running (`screen19.txt`, code v13): the near-wall mixing with the law's own shear (friction speed over 0.4 d) in place of the cell's. The cell's shear feeds on itself: weaker eddies, more shear, more mixing, weaker eddies. Expected if that loop makes the difference: at 45 degrees the eddies' share rises to more than 0.2 and bulk falls below +4 %.

## The near-wall mixing fed on itself, and my tilted walls sat in the worst place (written 28 December, 20:33)
Mix 3, 7 units, last 4 read. u: the mixing length with the law's shear (nominal friction speed); w: the same, and the tilted walls moved so that they lie midway between two layers of cells, as the flat wall does (`off`; until now they lay exactly on a layer of solid cells, so that the stairs stood on average half a layer, 0.12, 0.22 and 0.35 cells, inside the fluid at 14, 27 and 45 degrees); p: u with the pressure from the solid side taken one link back along the wall.
| run | bulk speed | friction | walls apart | eddies at 2.5 cells | rule |
|---|---|---|---|---|---|
| u flat | +2.3 % | 1.021 | 0.26 | 0.55 | no, friction 0.001 over |
| u 27 degrees | +4.5 % (rising) | 0.970 | 1.20 | 0.16 | no |
| u 45 degrees | +4.2 % (rising) | 0.897 | 0.20 | 0.20 | no |
| u 45 degrees, mix 4 | +4.8 % (rising) | 0.897 | 0.08 | 0.10 | no |
| w 14 degrees | +2.7 % | 0.998 | 0.93 | 0.38 | PASS |
| w 27 degrees | +5.0 % (rising) | 0.949 | 0.84 | 0.12 | no |
| w 45 degrees | +3.0 % (rising) | 0.947 | 0.12 | 0.28 | no |
| p 45 degrees | +0.4 % | 0.924 | 0.40 | noise, speeds of 5 to 7 friction speeds | dropped |
- Expected for u at 45 degrees: eddies above 0.2 and bulk below +4 %. Read: 0.20 and +4.2 %. The loop is real (0.09 to 0.20), not the whole cause. Kept: the cell takes the friction speed of the nearest wall cell (`near`, `mixlaw=1`, code v15).
- The place of the wall among the cells matters: 1.2 % of bulk speed at 45 degrees, nothing at 27. On an aerofoil the wall passes through every place, so both ends are to be read before the deciding runs; the deciding runs on tilted walls use the midway place, like the flat one. This is a change of the test, made before those runs; the worst place is reported beside it.
- Next (`screen22.txt`): shorter reach of the mixing, 2 and 1 cells, on all walls.

## Shorter reach of the near-wall mixing (written 28 December, 20:41)
Code v15 (law's shear, friction speed of the nearest wall cell), 7 units, last 4 read, tilted walls midway.
| run | reach, cells | bulk speed | friction | walls apart | eddies at 2.5 cells | rule |
|---|---|---|---|---|---|---|
| x2 flat | 2 | +1.3 % | 1.032 | 0.41 | 0.72 | no, friction |
| x2 45 degrees | 2 | +1.0 % | 0.995 | 0.29 | 0.64 | PASS |
| x2 27 degrees | 2 | +4.3 % (rising) | 0.953 | 2.00 | 0.15 | no |
| x1 27 degrees | 1 | +3.9 % (rising) | 0.970 | 1.39 | 0.19 | no |
- 45 degrees is mended by the shorter reach. 27 degrees is not: the reach is not its cause. Its first two rows of cells carry almost no eddies (0.02, 0.04 of 0.97, 0.92) and the walls disagree.
- CORRECTION (20:42) of the wall positions in the last two sections. Distances are measured from the cells' centres, and at slopes 0.25 and 0.5 the centres are already shifted: the first layers lie at 0.121 / -0.121 (14 degrees) and 0.224 / -0.224 cells (27 degrees) with `off=0`. So `off=0` IS the midway place there, and `off` 0.125 and 0.25 put a layer exactly on the wall, the worst place. At 45 degrees it is as written (off 0 worst, off 0.5 midway). Hence: w 14 degrees passed in the WORST place; u 27 degrees (+4.5 %, friction 0.970) was midway and w, x2 and x1 27 degrees were the worst place. The statement "the tilted walls lay in the worst place" holds for 45 degrees only.
- Running (`screen23.txt`), reach 2: the places not yet read (27 and 14 degrees midway, 14 and 45 degrees worst). `perwall.jl` reads the climbed and the descended wall apart: at 27 degrees both have next to no eddies in the first two cells, and the stream is 1.8 friction speeds slower along the climbed one.

## The wall itself kills the eddies next to it; the mirror wall (written 28 December, 21:15)
`wave.jl` (new): a uniform stream past a frictionless wall carries a weak wave that the flow equations keep, but for viscosity (0.99 after 500 steps, 40 cells of travel, wavelength 20 cells). What the walls leave of it in the first cells:
| wall | streaks | sideways wave | rolls |
|---|---|---|---|
| ghost (the wall used until now), flat | 0.68 to 0.74 | 0.93 to 0.96 | 0.43 to 0.49 |
| ghost, tilted | 0.85 to 0.88 | 0.46 to 0.84 | 0.15 to 0.65 |
| mirror (new), all | 0.94 to 0.97 | 0.86 to 0.97 | 0.45 to 1.7 (by variant) |
So the weak eddies near the wall are made by the wall treatment, on the flat wall too. Causes, each found by the test: (1) the stress of the wall cell came from differences of neighbouring speeds: it has to cancel the scheme's own smoothing (1/6 cell squared a step), and an error of 2 % leaves many times the fluid's viscosity; (2) what comes from behind the wall was made from the cell's own state, without the change along the wall (first and second slopes are needed: with the first alone rolls grow 1 % a step); (3) the speed normal to the wall was not mirrored; (4) the correction that takes back what a stretch of wall passes also took back the honest exchange between neighbours along the wall.
`stab.jl` (new): growth of weak random noise in 1000 steps, seven tilts and places. First forms grew 10 to 10^4 times. What made it stable: values, slopes and stress behind the wall from a quadratic fit over the fluid cells within 2.3 cells with EQUAL weights (weights that favour the near cells grow), lost mass returned to its own cell. Now 0.6 to 0.93 with nu 5e-4, at most 1.9 with 1e-4 (the bulk scheme alone: 2.7).
Kernel `mirror!` in `box.jl` (code v21); trial switches `MIRROR`, `FITW`. Running: the channel at four angles, midway, reach 2, two variants (`screen25`: c2; `screen26`: h2, with the shear of a normal speed that changes along the wall).
Also read (21:15), ghost wall, reach 2 (`screen23`): 14 degrees midway +2.0 %, friction 1.007, PASS; 27 degrees midway +3.6 %, 0.997, walls 0.95, PASS by a hair, still rising; worst places: 14 degrees +2.4 %, 1.008, walls 1.46, no; 45 degrees +1.9 %, 0.967, no.

## The mirror wall is dropped; a wall that conserves by construction (written 28 December, 22:12)

**What was tried after 21:15 and dropped.** All on the channel at 27 and 14 degrees, 1 to 1.5 units, `screen27` to `screen30`:

- The mirror wall (what arrives from the solid side is made from the state carried on behind the wall) grows a false long, smooth sideways motion. It is always the wall the stream descends that grows; the climbed one is fine. Weak waves without friction do not grow (`wave.jl` now prints the two walls apart).
- The cell's own value in place of the fit's (27 degrees: 22.15, friction 0.961, but the descended wall grows), the fit's bias taken out over a stretch of wall (v22: 20.88 at 27 degrees, no better; 14 degrees blew up at 0.94 units), the law's share of the links' momentum taken exactly (v23: all six runs blew up between 0.18 and 0.48 units).
- Reading: every form gives back, cell by cell, a momentum that the stair's faces take and the smooth wall would not. Those amounts are many times the friction itself, so small errors feed on themselves. More corrections of this kind do not cure it.

**The new wall** (`vbox.jl`, after Chen, Teixeira and Molvig, Int. J. Mod. Phys. C 9, 1281, 1998, the family of walls used in PowerFLOW). Each cell holds its exact fluid volume. Flat facets collect the particles that reach them in the step (volumes cut exactly out of the cells) and send the same mass back; a sliding speed along the wall is solved for, so that the fluid loses exactly the law's friction. No stair, no value carried on behind the wall, no number to tune, half the code.

`vplug.jl`, slopes 0, 1/4, 1/2, 1, three places of the wall among the cells each, double precision:

| | worst of the 12 |
|---|---|
| uniform stream after 1000 steps, change | 7e-14 |
| mass in a disturbed flow, 300 steps, change | 2e-16 |
| momentum along the wall beyond the law's friction, share of the friction | 2e-12 |

So the rule "uniform stream kept to 1e-6 at slopes 0, 0.25, 0.5 and 1" is met.

Running since 22:06 (`screen31.txt`, code in `results/code_v24`): the channel, flat and at 14, 27 and 45 degrees, two places of the wall each, 7 units, last 4 read.

## The deciding runs with the conservative wall, setting fixed 28 December, 22:16, before they start

`vbox.jl` (code v24): `sample=3.5 mix=2 sgs=wale csgs=0.5 sigma=1`, the settings of the screening runs, the same for every wall. On the card.

- C1: flat, 20 cells, plan 6.4 by 3.2 half-widths, 40 units, the last 24 read. C3: the same, tilted 1 in 4. C4 (27 and 45 degrees), the same. Each tilted wall at two places among the cells (`off=0` and `off=0.5`); **the rule of C3 now has to hold at both**.
- C2: flat, 40 cells, plan 3.2 by 2, 30 units, the last 16 read.
- Rules as at the top and in the amendment (walls less than 1 friction speed apart).
- Expected from the screening runs at 4 units (bulk 21.95 to 22.23, all alive): +1 to +2 % in all.

## Reading of the screening runs, two faults and a third cause (written 28 December, 23:00)

**Screening (code v24, 7 units, last 4 read; `results/logs/x_*.log`).** Bulk speed +0.7 to +2.0 % in all eight, friction 0.986 to 1.030, nothing blew up. At 14 and 27 degrees the wall the stream climbs is up to 1.6 friction speeds slower than the one it descends (limit 1); at 45 degrees 0.3 to 0.5.

**Fault 1, first order.** A cut cell handed on its mean, whatever part of it left. New (`sw=1`, code v25): every part carries the populations at its own centre, by the cell's velocity gradient (least squares over the neighbours' centres); the parts of a cell still add up to the cell. Exact test (`vshear.jl`: walls that pull with a given stress, the speed must grow linearly): largest error 0.02 to 0.11 cells x shear before, 3e-5 (flat) to 1.4e-3 (14 degrees) after, at every angle and place. The tests of `vplug.jl` hold as before (stream 1e-13, mass 2e-16, momentum 2e-12).

**Fault 2, a mistake of mine.** Which wall a cell belongs to was asked with a wrap a quarter of the box too early, so the cells at the upper wall took the friction speed of the lower one for their mixing. Found by the same test; corrected in v25. **The runs y_* (code v24) are void for that reason**; y_c1 was stopped at 9 of 40 units by its recorded number.

**The driver** spent about 85 % of a run on summing averages in slow code; corrected (a flat run now takes under 3 minutes, a tilted one about 5).

**Deciding runs with v25** (`screen33.txt`, same setting and lengths as fixed above):

| | bulk (21.79) | friction | walls apart (< 1) | |
|---|---|---|---|---|
| z_c1, flat | 21.80 | 1.012 | 0.04 | pass |
| z_c3, 14 degrees | 21.81 | 1.003 | 0.95 | pass |
| z_c3b, 14 degrees, wall half a cell further | 21.79 | 1.002 | **1.08** | **no pass** |

So C3 is not met: it has to hold at both places. The series was stopped after the case then running.

**Where the rest comes from.** The same channels without eddies, with a given mixing 0.4 u d (1 - d/2H) (`screen34.txt`, code v26): bulk 21.80, 21.82, 21.82, 21.86, 21.85 for flat, 14 (two places), 27 and 45 degrees, walls apart 0.00 to 0.01. **The wall treatment does not know the angle.** (Without `sw` the 14-degree case blew up at 5.2 units.) What is left is in the eddies on the grid.

**Third cause, in the lattice.** With nineteen directions the equilibrium carries <cx2 cy2> of a stream along z wrong by -rho uz2/6, and likewise the two others (`viso.jl`: -1.088e-3, -1.53e-4, -4.25e-4 for a stream of 0.05, -0.03, 0.08, which is that formula), so eddies feel how the stream lies on the grid. Known: Bauer, Silva and Ruede, J. Comput. Phys. 405, 109111 (2020), and arXiv 1803.04937. Code v27 adds the missing part to the equilibrium; all moments up to the third stay, the fourth are now right to rounding.

**Deciding runs again with v27** (`screen35.txt`): the same eight cases, setting and lengths, nothing else changed; first the one that failed. Expected: walls apart clearly below 1 at 14 degrees; bulk within 1 %.

(The name `s_flat` had been used on an earlier run of today; its reading is in the private repository at d5cef217.)

## STEP 1 PASSED (read 29 December, 00:00): one setting, all eight cases, code v27
| | bulk (21.79) | friction | walls apart (< 1) | last two quarters |
|---|---|---|---|---|
| w_c1, flat, 20 cells | 21.87 (+0.3 %) | 1.007 | 0.07 | 21.88, 21.87 |
| w_c2, flat, 40 cells | 22.25 (+2.1 %) | 1.005 | 0.08 | 22.25, 22.30 |
| w_c3, 14 degrees | 21.82 (+0.1 %) | 1.003 | 0.79 | 21.81, 21.80 |
| w_c3b, 14 degrees, other place | 21.82 (+0.2 %) | 1.002 | 0.80 | 21.81, 21.81 |
| w_27, 27 degrees (extra) | 21.86 (+0.3 %) | 1.008 | 0.89 | 21.86, 21.85 |
| w_27b, other place (extra) | 21.84 (+0.3 %) | 1.009 | 0.94 | 21.83, 21.84 |
| w_45 (extra) | 21.68 (-0.5 %) | 1.008 | 0.05 | 21.66, 21.61 |
| w_45b (extra) | 21.69 (-0.5 %) | 1.002 | 0.06 | 21.67, 21.68 |

C1, C2 and C3 (both places) pass with the same setting; the uniform stream was kept to 1e-13 at every slope (`vplug.jl`). **Not as I expected in two points:** the walls at 14 and 27 degrees are 0.79 to 0.94 apart, under the limit but not clearly (the difference sits in the first five cells, 1.3 to 1.6 there); and the finer mesh is not nearer to the reference: +2.1 % at 40 cells against +0.3 % at 20, the whole profile 0.3 to 0.6 too fast. So part of the agreement at 20 cells is two errors that cancel, and refining is no proof of accuracy yet. Not included in the wall: the pressure change along it (needed for steps 2 and 3).
**Next: report, ask before step 2 (hump).**
