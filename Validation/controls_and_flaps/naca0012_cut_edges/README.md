# NACA 0012 with its trailing edge cut off, Re 6 million

**In one sentence:** the drag added by going from a 0.7 % to a 1.4 % thick trailing edge is 15 % too much, within the limit, but for a 4 % thick edge we compute a third too little of it; the numbers come from our notes on old runs of another solver, whose raw files no longer exist, and the repeat is queued.

## What is tested
A section whose end is cut off square has a blunt trailing edge, and the slow flow behind it pulls the section back. The test asks how much drag this costs.

## The reference
Smith and Schaefer, NACA TN 2074 (1950), low-turbulence tunnel at Langley: a NACA 0012 model, cut off at 98.5, 96.0 and 87.5 % of its chord. Drag at zero lift, rough nose, figure 6.

## Our calculation
| | |
|---|---|
| Solver | our **compressible** solver of October 2026, march in time, SST turbulence model, turbulent from the nose |
| Stream | Re 6.0 million, Mach 0.15, 0 degrees |
| Mesh | 256 x 128 cells for the sharp section, a block more behind the blunt edge |
| Runs | four; the drag is the mean over the last time the stream needs to pass the section |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Drag added from the first to the second cut (edge 0.68 to 1.40 %) | 0.00126 | 0.00145 | +0.000190 | 0.000500 | agrees |
| Drag added from the first to the third cut (edge 0.68 to 4.01 %) | 0.0154 | 0.0102 | -34.1 % | 25.0 % | **does not agree** |
| Drag, uncut (ours with a sharp edge) | 0.00983 | 0.00798 | -18.8 % | for information |  |
| Drag, edge 0.68 % thick | 0.0100 | 0.00852 | -15.0 % | for information |  |
| Drag, edge 1.4 % thick | 0.0113 | 0.00997 | -11.7 % | for information |  |
| Drag, edge 4.01 % thick | 0.0255 | 0.0187 | -26.6 % | for information |  |
<!-- end of results -->

Limits: for the two increases written down before the runs; the version history shows it. The first one, 0.0005, is wide: it is 40 % of the increase it judges. The drag itself is given for information.

![Drag against the thickness of the trailing edge](results/drag.png)

## What to keep in mind
- **The raw runs are deleted,** and so is our copy of the report. The numbers come from our reading notes of 6 October 2026.
- **This is not the low-speed solver of the other cases in this folder.** The compressible solver has changed since as well. The runs to repeat are prepared in `setup` for the low-speed solver.
- **Our drag is 12 to 27 % below the tunnel's.** Part of it is the rough nose of the model: grains over the first 8 % of the chord, which we do not model. With a smooth nose the tunnel measured much less (0.0066 for the thinnest cut). That is why the increase is judged and not the level. Against the smooth nose the increase to the thickest edge is 17 % too small instead of 34.
- **Behind the thickest edge the flow swings.** The first run was too short to settle and gave 0.0184; it was continued to three times the length and gave 0.0187, which is used here. A steady picture of such a flow, in two dimensions, is a weak model.
- The uncut section was computed with a sharp trailing edge; the model's edge was 0.25 % thick.
- **There is no mesh check** for the two thicker edges.
- An independent reviewer checked the reading in October 2026.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables but checked no number at its source. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on a computer with an NVIDIA card:

```
julia --startup-file=no --threads=2 --project=third_party/JXfoil Validation/controls_and_flaps/gaw1_aileron20/setup/run_control.jl controls_and_flaps/naca0012_cut_edges my_results run cut_b
```

This uses the present low-speed solver and its steady march. The other runs are named in [`setup/run.toml`](setup/run.toml).
