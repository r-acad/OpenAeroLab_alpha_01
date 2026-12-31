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

## How far it is proven

- **Channel:** with one and the same setting it passes flat walls and walls tilted by 14, 27 and 45 degrees: the bulk speed within 2.1 % of the reference (the rule allowed 5 %).
- **Hump:** not solved, but the flow now separates by itself. The separated zone is 0.435 chord long in the wind tunnel. With 300 cells a chord there is almost none (0.03), with 600 from 0.35 to 1.25 chord it is 0.33 long, and with 1200 at the edge besides, 0.54. So the length still depends on the cells at the edge, and the runs so far were narrow (0.1 chord) and short. Patches of finer cells work since they carry a little damping (`sigma=0.98`, the default with `fine`): behind a steep drop at the hump's edge the flow returns at 1.152 chord with a patch and at 1.146 with fine cells everywhere, in less than a third of the time. Without the damping a false pressure jump stands at the patch's front and the flow returns at 1.27. The answer still depends on the cells at the edge: 1.06, 1.15 and 1.22 chord with 300, 600 and 1200 cells a chord there.
