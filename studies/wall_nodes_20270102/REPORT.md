# Wall nodes of the low-speed meshes: reading (plan item LOW-4)

2 January 2027, 04:08 to 05:40 Madrid time. Rules: [PLAN.md](PLAN.md). Independent review: [REVIEW_K.md](../reviews_20270101/REVIEW_K.md), accept with changes; the changes are in this version. No flow was computed.

**Answer: on every low-speed mesh that was built, the wall nodes lie on the section's curve to 5e-15 chord. The rule allows 1e-10. Nothing in the mesh maker had to be repaired.** The reviewer found the same on 24 meshes of their own choice. Airfoil Lab's transonic, cavitation and lattice meshes were not looked at.

| Mesh | Sections | Largest distance from the curve (chords) | Rule (1e-10) |
|---|---|---|---|
| 1. Closed edge, Standard and Fine | 0012, 2412, 4415 | 1.0e-15 | met |
| 2. Thick edge, Standard and Fine | 0012, 2412, 4415; 2412 with a Gurney flap; 4412 with lines along streamlines | 1.1e-15 | met |
| 3. Control down 20 and up 15 degrees, closed and thick edge, Standard and Fine | 2412, hinge at 0.75 | 9.6e-16 | met |
| 4. Main and flap; slat, main and flap; two finenesses | 12 % sections | 4.5e-15 from the smoothed outline | met |
| 5. The solver's own refinement by midpoints, not used by the app | 2412 | **7.2e-5** | **not met, as expected** |

These distances are the rounding of the search, not of the mesh: with another search the reviewer gets 2.5e-16 at most.

**The check can fail:** a node moved by 1e-9 chord was found, at 1.0e-9. But it uses the curve function of the mesh maker itself. The reviewer replaced that function by straight lines, and the check still passed with nodes 1.7e-3 chord off the section. The test now also measures against the section's formula.

**Mesh 5.** The help of `PB_MESH_REFINE` now says that the new nodes lie off the section and gives the size. The app asks for `curve` wherever it refines, which is on thick edges only; the test checks that.

**How far the curve is from the section as defined (no limit was set).**

| Section | Largest distance (chords) |
|---|---|
| NACA 0012 and 2412 by number, thick edge (4,097 points from the formula) | 1.8e-10 |
| NACA 4415 by number | 1.0e-8, at x 0.40, where the formula's curvature jumps |
| NACA, closed edge, from a file of 401 points | 1.7e-7 to 3.4e-7 |
| Drawn in the app (401 points) | 3.3e-7 |
| A file of 35 points with 4 decimals (reviewer) | **5.9e-4, at the nose** |
| Several elements: the outline smooths the points it is given | 9.8e-5 with the test's tolerance, 4.4e-4 with the default one (reviewer) |

So the error of the geometry sits in the file, not in the mesh. For a coarse file, and for sections of several elements, it is larger than that of the midpoints in row 5. The app gives no warning for a coarse file yet.

**What was not as planned**
- The plan was written at 04:07:48 and the first measurement ran after it, but it was committed only with the first results (a45f54b7). Only the file times show the order.
- The closed edge first gave no mesh: the app no longer takes the setting `sharp` from a request and chooses it from the section file. The closed sections are therefore coordinate files from the formula. The NASA file of NACA 0012 cannot be reached from the page with a NACA number and was not measured.
- **My first commit would have stopped every low-speed run in the app:** the new help text changed the checksum of a solver file, and the app's list still held the old one. The review found it; my test went round that check. The list is corrected, and the test now asks it first.
- The first version of this report blamed the decimals of the file for the 1.8e-10. Wrong: the points are exact to 6e-15, and the distance is that of the curve between them.
- `results/test1.txt` to `test3.txt` end with failures, all mistakes of the test itself. `results/test4.txt` is the run of the version after the review: 101 checks, all passed.

**Files.** `measure.jl` (the measurement), `results/` (its output). Automatic test: `tools/tests/pbcav_wall_nodes.jl` on branch `wall-nodes` (ea18021), not in `main`.
