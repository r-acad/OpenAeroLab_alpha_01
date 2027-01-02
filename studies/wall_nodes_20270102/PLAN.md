# Do the wall nodes of the low-speed meshes lie on the section? (plan item LOW-4)

Written 2 January 2027, before any measurement. No flow runs.

**Question.** Rule G1 of the mesh standard: every wall node within 1e-10 chord of the curve that the mesh maker reads, on every level. The audit of 1 January found no such check for the app's meshes.

**Curve.** One element: the mesh maker's own curve through the points of the section file (`section_curve`). Several elements: the element's outline (`ElementOutline`). Distance: nearest point of that curve, found along the curve from the node before it.

**Meshes.**
1. App, closed trailing edge: Standard and Fine, three sections.
2. App, thick trailing edge: Standard and Fine, three sections; one with a Gurney flap.
3. App, a control turned 20 degrees, closed and thick edge, Standard and Fine, with its hinge cells.
4. Several elements: main section with slotted flap, and with slat and flap.
5. The solver's own refinement by midpoints (`PB_MESH_REFINE` left at its default, `PB_MESH_LEVEL=1`), which the app does not use. Expected to fail: the new nodes lie on the chords.

**Rule.** Meshes 1 to 4: largest distance at most 1e-10 chord. A mesh that fails is repaired in the mesh maker. Mesh 5: if it fails, the guide and the knob's help say so, and the app must not be able to reach it.

**Second number, no limit:** distance of the wall nodes from the section as it is DEFINED (the NACA formula; the spline of a section drawn in the app), because the file between holds points with a limited number of decimals and the curve between them is not the definition. It says how large the error of the geometry is, also with respect to the drag effects we look for.

**The check must be able to fail:** one wall node moved by 1e-9 chord along the normal is found.

**Then:** the check as an automatic test, an independent review, the level of C5 G and C8 G at the next scoring.
