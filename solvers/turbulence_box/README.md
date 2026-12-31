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
| `channel.jl` | turbulent flow between two flat or tilted walls |
| `hump.jl` | separation behind the hump of the NASA test case (`data/hump_lower.dat`, `hump_upper.dat`, from NASA's Turbulence Modeling Resource) |
| `checks/` | collision, laminar channel, uniform stream, shear wave and vortex through a patch |

## Run

From a folder of your own: results go to `results/runs` in it. `<repo>` is the repository's folder.

```
julia --startup-file=no --threads=4 --project=<repo>/solvers/pbcav_s1030/src/pbcav <repo>/solvers/turbulence_box/hump.jl try device=cpu m=40 units=2 block=1 every=5
```

This takes under a minute and only shows that it works: 40 cells a chord are far too few. The runs of the study have 300 to 600 cells a chord on a card (leave out `device=cpu`); the keys stand at the top of `hump.jl`. `channel.jl` compares with the channel of Lee and Moser (J. Fluid Mech. 774, 395, 2015). Their profile is not included: save `LM_Channel_2000_mean_prof.dat` from https://turbulence.oden.utexas.edu in `data/`.

Cost: the 19.7 million cells of the hump's box with its two patches take 40 ms a step on an RTX 3080 (71 ms before 1 January 2027; on the processor the results are the same bit for bit), about 1.7 hours for 40 chords of travel.

## How far it is proven

- **Channel:** with one and the same setting it passes flat walls and walls tilted by 14, 27 and 45 degrees: the bulk speed within 2.1 % of the reference (the rule allowed 5 %).
- **Hump:** the flow separates by itself, and with fine enough cells and a wide enough box the separated zone is close to the wind tunnel's: 0.415 chord long against 0.435 (it leaves the wall at 0.680, tunnel 0.665, and returns at 1.095, tunnel 1.10; mean of 25 chords of travel, the two halves 0.416 and 0.412). A mean of 10 chords of the same box gave 0.437, so means that short are good to about 5 %. The setting is `m=300 span=0.2 fine=0.35:1.25:0.2,0.55:0.9:0.16 slim=0.02 soft=1 law=1`: 300 cells a chord, 600 around the hump's rear, 1200 at the edge where the flow leaves the wall; 20 chords take 93 minutes on one card. **The test is not passed:** the speed profiles behind the edge are off by 0.080 of the stream's speed (NASA's SST 0.127, SA 0.062; the rule asks for 0.040). The layer that arrives at the edge has the tunnel's thickness but is about twice as agitated near the wall; the mixing is then too strong just behind the edge (1.6 times the tunnel's) and too weak further back (0.82 to 0.85 times). For comparison, NASA's results with SA and SST make the separated zone 39 and 42 % too long, this one is 4.5 % too short; the pressure over the zone is off by 0.041 here, by 0.051 with SA and by 0.067 with SST. The length depends on both cells and width: with 600 cells at the edge it is 0.16, and in a box half as wide 0.33 (600 cells) or 0.54 (1200), because a narrow box holds the mixing down by a third to a half. Patches of finer cells work since they carry a little damping (`sigma=0.98`, the default with `fine`): behind a steep drop at the hump's edge the flow returns at 1.152 chord with a patch and at 1.146 with fine cells everywhere, in less than a third of the time. Without the damping a false pressure jump stands at the patch's front and the flow returns at 1.27.
