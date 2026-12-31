# The solvers

All programs are written in Julia. The app (`apps/airfoil_web`) uses the first three by itself; the others are started from a command line.

| Folder | What it computes | Used by the app |
|---|---|---|
| `pbcav_s1030` | airfoils at low speed: steady and unsteady flow, transition, controls, several elements, exact sensitivities | yes |
| `../src/cmesh`, `../src/compressible` | airfoils at transonic speed | yes |
| `../src/octree_q19` | bodies in three dimensions by the lattice-Boltzmann method | yes |
| `hydrofoil` | hydrofoil sections in water, with vapour; exact derivatives; design with several operating points and a flap | no |
| `transonic` | transonic sections: exact matrix of a steady flow, exact derivatives, drag minimisation, growth of disturbances (buffet) | no |
| `turbulence_box` | eddies near walls and separated flow in a box, by the lattice-Boltzmann method, on a graphics card or the processor | no |
| `low_speed_stability` | whether a steady low-speed flow would last: its slowest and fastest growing disturbances | no |
| `shared` | what several of them use: the description of a section's curve, the reading of transition from a pressure distribution | - |

The panel method for quick answers is `../third_party/JXfoil`.

Each folder has its own README. `julia --startup-file=no tools/tests/run_all.jl solvers` runs the checks of the last five; GitHub runs them on every change. The comments in the programs name dates, run names and "development notes": those are the working notes of the project, not all of which are published.
