# Changing and repanelling a section, against the program XFOIL

**In one sentence:** when our tools change a section's thickness, camber, nose, trailing edge or panels, the result lies within 0.000003 of the chord of XFOIL's if both search equally finely, and within 0.00004 with our finer default.

## What is tested
The tools with which a designer changes a section without a flow calculation, and the one that puts panels on it. On one metre of chord, 0.000001 of the chord is a thousandth of a millimetre.

## The reference
XFOIL 6.97 by Drela and Youngren: its geometry menu, its panelling, its five-digit sections, run by us on the same coordinates. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Program | geometry tools of the panel method JXfoil, version of 7 December 2026. No flow is calculated, so the choice of the boundary-layer equations does not matter here |
| Operations | 37 commands or chains of commands on a section, of which 32 change it, four only print its numbers and one turns it and turns it back: thickness, camber and the places of both, nose radius, gap at the trailing edge, rotation, scaling, mirror image, blend of two sections, and chains of these; 21 panellings and five-digit sections; 19 operations that add points or stretch the thickness |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Section changed (37 operations), XFOIL's own search tolerance | see figure | see figure | +2.52e-06 chord (largest of 37 points) | 5.00e-05 chord | agrees |
| The same with our default, finer tolerance | see figure | see figure | +3.96e-05 chord (largest of 37 points) | 5.00e-05 chord | agrees |
| Panels and five-digit sections (21 operations): distance from XFOIL's line | see figure | see figure | +1.64e-07 chord (largest of 21 points) | 5.00e-05 chord | agrees |
| The same: distance between points of the same number, along the outline | see figure | see figure | +1.32e-05 chord (largest of 21 points) | 5.00e-05 chord | agrees |
| Points added and thickness stretched (19 operations) | see figure | see figure | +5.00e-07 chord (largest of 19 points) | 5.00e-05 chord | agrees |
<!-- end of results -->

Limits: none was written before these runs, and the common list has none for shapes. The limit used is 0.00005 of the chord, which was written on 11 December 2026 for another comparison with XFOIL, the one of [flap outlines](../xfoil_flap_outline/README.md), and is taken over here after the event.

![A changed section and the distances](results/tools.png)

## What to keep in mind
- The first two lines of the table, and the last, give the distance between points of the same number; the right picture gives the distance off the line, which is smaller.
- **Two lines for the same 37 operations.** To change thickness or camber, both programs look for the point opposite each point. XFOIL stops this search at 0.00001; our default is much finer. With XFOIL's setting the outlines agree to 0.000003; with ours they differ by up to 0.00004, which is then XFOIL's search error.
- XFOIL also prints numbers such as thickness, camber, areas and angles: 425 in these cases. 407 of ours agree to its last digit with its setting, 383 with our default. The reviewer repeated this count on 2 January 2027 with the present version and found the same.
- What is left is XFOIL's single precision and the seven digits it writes.
- After repanelling, points sit up to 0.000013 of the chord further along the outline, but not off it.
- XFOIL's command that rounds corners by editing with the mouse has no counterpart in our tools. The plain flap has [its own report](../xfoil_flap_outline/README.md), because its outline does differ.
- **Review:** on 2 January 2027 an independent reviewer traced the numbers of this page to their source. They ran XFOIL and our tools again on every case, with the same result. After it the description of the 37 operations was corrected. The change has not been reviewed again.

## Repeat it
The package's tests hold many of these operations with XFOIL's numbers and run after every change:

```
julia --project=third_party/JXfoil third_party/JXfoil/test/runtests.jl
```

The scripts of this comparison, and the outlines of both programs, are in `studies/jxfoil_parity_20261207`; `setup/operations.toml` names our function for each of XFOIL's commands.
