# Changes

What is new in the main line, newest first. **Results that change** come first in each entry: if you compare a new run with an older one of your own, look there.

## January 2027

### Results that change

| Program | Which runs | By how much | To get the old behaviour |
|---|---|---|---|
| Panel method (JXfoil, also in Airfoil Lab), with friction | Sections whose trailing edge is **closed**. Sections with an open edge and all runs without friction keep every digit | Lift: 1 % more on a thin edge (4 degrees), 2 to 10 % on NACA 0012 and 0015, 20 to 40 % on NACA 4415 and 23021 with early transition. Drag with fixed transition: up to 5 % either way. Largest lift: 4.5 to 4.9 % higher on the two sections tried. Hinge moments change most | `equations = :xfoil`, which goes on repeating XFOIL |
| Octree solver (Aero Lab, on the processor) | Half models; cases with `slip` sides; moments; ground cases; mean loads; files whose settings used to be passed over in silence; meshes with a relaxation time near 1 | From nothing to a factor of 2. The guide lists each case: [results computed before 2 January 2027](src/octree_q19/README.md) | none: the old values were wrong |
| Turbulence box | Runs with finer patches, at the patch's inflow and outflow, and the friction read under a patch | On NASA's hump the separated zone is 1.8 % longer than measured; before, 4.5 % shorter was read | none |
| Airfoil Lab, Design page | Shapes with a flap: the flap is now turned by the Lab's own function, so that both pages run the same outline | Hardly visible: angle by up to 0.003 degrees, drag 0.05 %, lowest pressure coefficient 0.012 (18 shapes at lift 0.3) | none |

Saved meshes and states of the octree solver are made again; a run stopped with an earlier version cannot be continued.

### New

- **Validation:** 134 cases, one folder each, compare the solvers with measurements, exact solutions and other programs, and say where they are weak: [Validation](Validation/README.md). A tool draws the figures and works out every number of the tables from the stored results. The ZIP download leaves the folder out.
- **Airfoil Lab, RAE 2822, NASA's Case 6:** one measured pressure at the nose has the wrong sign in NASA's file; it is corrected from the printed report.
- **Studies:** ten studies and 21 independent reviews as they stand on 2 January, in [studies](studies/README.md).
- **Panel method:** derivatives by thickness, camber and angle with friction agree with exact references, and are refused where the restarted solution is not the given one. The guide says how many panels are enough, from forty counted cases.
- **Airfoil Lab, low-speed CFD:** the note under the lift curves names the largest lift of the settled angles, the angles that did not settle, and what wind tunnels would probably measure.
- **Error bands:** for each solver and quantity, how far our results lie from measurements and where a new section will probably lie, computed from the validation cases ([error bands](Validation/ERROR_BANDS.md)). The note under the lift curves uses them, for the low-speed solver and the panel method.
- **Octree solver:** a misspelt or contradictory setting stops the run and is named. A resumed run equals the unbroken one to the last bit.
- **Turbulence box:** wrong inputs are refused by name before the run; the same seed gives the same starting noise on processor and card.

### Tests

- Every wall point of every low-speed mesh lies on the section's curve to 1e-10 chord.
- The hydrofoil solver settles a small cavity from nothing, with its length, volume and loads.
