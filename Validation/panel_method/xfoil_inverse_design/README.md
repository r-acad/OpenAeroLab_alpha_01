# Sections designed from a wanted speed, against the program XFOIL

**In one sentence:** a section designed from a wanted surface speed comes out within 0.000012 of the chord of XFOIL's in 43 of 49 designs, within 0.0001 in four more special ones, one design runs away in both programs, and one could be compared by its coefficients only.

## What is tested
The opposite of a flow calculation: the designer gives the speed along the surface and the program finds the section. One tool redraws the whole outline, the other only a part between two points.

## The reference
XFOIL 6.97 by Drela and Youngren, menus MDES (whole outline) and QDES (a part), run by us with the same wanted speeds. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Program | inverse design tools of the panel method JXfoil, version of 8 December 2026. Without friction, so the choice of the boundary-layer equations does not matter here |
| Whole outline | 26 designs on four sections: unchanged speed, faster or slower parts, smoothing, symmetry, other edges, a given lift |
| A part of it | 23 designs on three sections: faster or slower between two points, on either side or round the nose, with and without conditions on the ends, up to Mach 0.6 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Whole outline (25 designs): largest distance from XFOIL's points | see figure | see figure | +2.86e-06 chord (largest of 25 points) | 5.00e-05 chord | agrees |
| Whole outline: lift of the speed, worst point (lift above 0.1) | see figure | see figure | -0.00996 % (largest of 35 points) | 1.00 % | agrees |
| Part of the outline, ordinary designs (18): largest distance | see figure | see figure | +1.19e-05 chord (largest of 18 points) | 5.00e-05 chord | agrees |
| Part of the outline, with conditions on both ends (3): largest distance | see figure | see figure | +9.26e-05 chord (largest of 3 points) | 5.00e-05 chord | **does not agree** |
| Part of the outline that ends beside a sharp trailing edge (1): largest distance | 0 chord | 7.72e-05 chord | +7.72e-05 chord (largest of 1 points) | 5.00e-05 chord | **does not agree** |
| Ordinary designs: what the design moved, worst case | see figure | see figure | +0.00515 chord (largest of 18 points) | for information |  |
| Ordinary designs: free parameters of the speed | see figure | see figure | +0.000184 stream speeds (largest of 17 points) | for information |  |
<!-- end of results -->

Limits: none was written before these runs, and the common list has none for shapes. The limit used is 0.00005 of the chord, which was written on 11 December 2026 for another comparison with XFOIL, the one of [flap outlines](../xfoil_flap_outline/README.md), and is taken over here after the event. The lift has the common limit of this folder ([list](../../README.md)).

![Speed asked and delivered, and the change of the section](results/design.png)

## What to keep in mind
- **The section does not get the full speed that was asked, in either program.** In the picture 0.037 more was asked at the peak and 0.024 is delivered, because the new part must join the old one. With the other tool 70 to 81 % of a change is left. Design in several rounds: read the speed of the new section and ask again.
- **The two lines that miss the limit** are designs with conditions on the curvature at both ends, and one that ends one point away from a sharp trailing edge. There the answer reacts strongly to rounding, and XFOIL works in single precision: errors of XFOIL's size, added to our equations on purpose, moved our answer as much. Our answer is the more exact one, but this is our own finding, not a reviewer's.
- A design that starts right at a sharp trailing edge has no solution. XFOIL moves the points by thousands of chords; ours stops and gives the old section back.
- XFOIL's second menu works with the mouse only. For this comparison three commands were added to it, to mark points, read a speed and write the result. Its equations were not touched.
- **Review:** on 2 January 2027 an independent reviewer traced the numbers of this page to their source. They ran both programs again on every design, with the same result, and asked for no change.

## Repeat it
The package's tests hold 15 of these designs with XFOIL's numbers and run after every change:

```
julia --project=third_party/JXfoil third_party/JXfoil/test/runtests.jl
```

The scripts of this comparison are in `studies/jxfoil_parity_20261207`; `setup/designs.toml` names our functions. The comparison itself needs XFOIL.
