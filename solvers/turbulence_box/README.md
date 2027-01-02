# Turbulence box

A lattice-Boltzmann solver for one box of equal cells that carries the eddies themselves instead of a model of their mean effect. It was written to find out whether such a box can repair what the airfoil solvers get wrong behind the separation. That coupling does not exist yet.

- **Lattice:** 19 directions, the collision and subgrid models of `src/octree_q19`, with a correction for streams that run across the grid.
- **Wall:** it may cut the cells at any angle. Each cell holds its fluid volume; particles that reach the wall come back with the friction of a wall law, and mass and momentum are kept to rounding (`vbox.jl`, after Chen, Teixeira and Molvig, 1998).
- **Hardware:** a graphics card (NVIDIA) in 32 bits, or the processor.

| Program | What it does |
|---|---|
| `box.jl`, `vbox.jl`, `hbox.jl` | the solver: equal cells; the wall at any angle; curved walls with inflow and outflow |
| `patch.jl` | patches of finer cells inside the box |
| `inflow.jl`, `law.jl` | the oncoming layer with made-up eddies; the friction of a layer that is not in balance |
| `inputs.jl`, `finest.jl` | reading the words of the command line; friction along the wall from the finest cells at each place |
| `channel.jl` | turbulent flow between two flat or tilted walls |
| `hump.jl` | separation behind the hump of the NASA test case (`data/hump_lower.dat`, `hump_upper.dat`, from NASA's Turbulence Modeling Resource) |
| `checks/` | collision, laminar channel, uniform stream, shear wave and vortex through a patch; walls, friction, inflow and driving force |

## Run

From a folder of your own: results go to `results/runs` in it. `<repo>` is the repository's folder.

```
julia --startup-file=no --threads=4 --project=<repo>/solvers/pbcav_s1030/src/pbcav <repo>/solvers/turbulence_box/hump.jl try device=cpu m=40 units=2 block=1 every=5
```

This takes under a minute and only shows that it works: 40 cells a chord are far too few. The runs of the study have 300 to 600 cells a chord on a card (`device=cuda`; the default is the processor). The keys stand at the top of `hump.jl`. A word that the programs do not understand is refused, and a run that fails prints "blew up" and ends with exit code 1. `channel.jl` compares with the channel of Lee and Moser (J. Fluid Mech. 774, 395, 2015). Their profile is not included: save `LM_Channel_2000_mean_prof.dat` from https://turbulence.oden.utexas.edu in `data/`.

Cost: the 42.9 million cells of the hump's box with its two patches take 40 ms a step on an RTX 3080 (71 ms before 1 January 2027; on the processor the results are the same bit for bit), about 1.7 hours for 40 chords of travel.

## How far it is proven

- **Channel:** with one and the same setting it passes flat walls and walls tilted by 14, 27 and 45 degrees: the bulk speed within 2.1 % of the reference (the rule allowed 5 %).
- **Hump: a useful result, but the test is not passed.** The flow separates by itself, and with fine enough cells and a wide enough box the separated zone is close to the wind tunnel's: 0.443 chord long against 0.435. It leaves the wall at 0.665 (tunnel 0.665) and returns at 1.108 (tunnel 1.10); mean of 25 chords of travel, both halves 0.443. This is read from the friction on the finest cells at each place. Read from the stream next to the wall the zone is 3 % too short, so its length is right to within about 5 %. (Until 2 January 2027 this page said 0.415, read from the coarse cells, which under a patch only hold the patch's means.) The rule set beforehand also asked that the speed profiles behind the edge be within 0.040 of the stream's speed; they are off by 0.080.

  Only one published run read here meets that limit. The speeds are read with one measure for all (heights up to 0.149 chord, which gives this box 0.084 instead of 0.080) from the curves in Stich et al. (AIAA, 2019); the lengths are from their Table 2, those of the two RANS runs from NASA's own results files:

  | Run | Length of the separated zone | Speed profiles off by |
  |---|---|---|
  | NASA, hybrid (ZDES) | +5.1 % | 0.038 |
  | NASA, lattice-Boltzmann, 105 million cells | +7.1 % | 0.041 |
  | NASA, RANS with SA | +39 % | 0.065 |
  | NASA, wall-resolved large-eddy, 420 million cells | -1.1 % | 0.074 |
  | PowerFLOW, periodic | +10.3 % | 0.082 |
  | **This box, 42.9 million cells** | **+1.8 %** (good to about 5 %; -3 % by the stream at the wall) | **0.084** |
  | NASA, RANS with SST | +42 % | 0.134 |

  The mixing just behind the edge is 1.5 to 1.6 times the tunnel's in all four eddy-resolving runs where it was read, NASA's three and this one; further back it is too weak here (0.82 to 0.85 times). The pressure over the zone is off by 0.041 here, by 0.051 with SA and by 0.067 with SST. The layer that arrives at the edge has the tunnel's thickness but is about twice as agitated near the wall.
- **What the hump needs:** `m=300 span=0.2 fine=0.35:1.25:0.2,0.55:0.9:0.16 law=1`, that is 300 cells a chord, 600 around the hump's rear, 1200 at the edge where the flow leaves the wall. With 600 cells at the edge the zone is 0.195 long, and in a box half as wide 0.36 (600 cells) or 0.57 (1200), because a narrow box holds the mixing down by a third to a half. A mean of 10 chords is good to about 5 % in length.
- **Patches of finer cells** carry a little damping (`sigma=0.98`, the default with `fine`): behind a steep drop at the hump's edge the flow returns at 1.152 chord with a patch and at 1.146 with fine cells everywhere, in less than a third of the time. Without the damping a false pressure jump stands at the patch's front and the flow returns at 1.27. A patch may begin right at the edge of the patch around it (check P7). It may not reach into the two top layers of the patch around it, which are filled last; such a patch is refused. Who calls `HBox.setup` and `Patches.add!` directly must set `sigma=0.98` for the box; the patches take it over. They must also set `slim` and `soft` (below): there both start from 0.
- **A stalled wing section was tried and failed** (1 January 2027, `studies/lbm_section_20261231/REPORT.md`): the flow stayed attached where the tunnel shows it separated. Use the box where the shape fixes the place of separation, not to predict stall on a smooth section.
- **Two settings have only the hump as evidence.** `slim=0.02` (extra viscosity in thin cut cells) and `soft=1` (pressure waves leave through the inflow) are the defaults since 2 January 2027; with 0 and 0 the run over the hump fails before 2.5 chords of travel. They are the defaults of `hump.jl` only. A command of before that day without these two words now gives other numbers; write `slim=0 soft=0` to have the old ones. `slim` has a price: in the check with a pressure wave along a wall the error of the wall pressure rises from 1.7, 0.5 and 0.5 % to 2.2, 0.7 and 0.9 %. The channel runs have no inflow and use neither setting, so their proof does not cover them, nor the friction out of balance (`law=1`).
- **Other numbers than before 2 January 2027:** `sgs=vreman` starts from its usual constant 0.07 (before: 0.5, the one of WALE), and with `law0` below 5 the means for `law=1` are gathered from `law0/2` on (before: from 2.5 chords on).
- **Known mark at the inflow:** in the first three or four columns the pressure at the wall is too high, by 0.08 to 0.10 in Cp, and the speed there 8 to 9 % low (40 and 100 cells a chord; 0.04 and 5 % over five columns with 300, before the repairs of 2 January 2027). It is gone within 20 cells. Begin the box well ahead of the place you study.
