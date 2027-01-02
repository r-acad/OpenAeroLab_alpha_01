# Airfoil Lab

Run the [root setup](../../README.md#install-and-launch) first. Launch with
`run.cmd` on Windows, `bash run.sh` on Linux or `bash run.command` on Mac.
The app uses the repository's solver `src/` and bundled `solvers/` sources. Saved
studies use their own folder for new results; unsaved studies and lookup records
use the sibling private development directory (or `LUDWIG_PRIVATE_ROOT`).

## Design search

Open **Design** or follow **Design search** from the Workbench home page.
Choose a NACA four-digit section, import a DAT or Lab NURBS definition, or use
**Compare this section in Design** from the Airfoil step. The outline preview
uses the same nominal geometry as the search. Set the chord in millimetres.
Air uses metres per second and section lift coefficient. Switching fluid resets
the flow defaults, so check the trip, density and viscosity before evaluating.

In water, enter your own **Sailing conditions**, up to twelve. Each row has its
speed in knots, the load on the whole foil in kN, the depth in metres and the
flap angle (hinge at 75% of the chord). **Span** is the part of the foil that
carries the load. The lift per metre at the section is the load over the span,
times **Local / mean load**: 1 for a load spread evenly, 1.27 in the middle of
an elliptic distribution. **Speed ±** and **Depth ±** apply to every condition.
Before a run, **What each condition asks for** shows the lift coefficient, the
Reynolds number and the lowest pressure coefficient that the section may reach.
A condition that needs a lift coefficient above 2.5 is refused.

A shape must pass every condition, with its flap set as the condition says. The
ranking uses the highest drag of all; with more than one condition the average
is listed too. Select a row under **Operating points** to see, save or copy the
outline with the flap of that condition. A water study saved before the
conditions existed opens with one condition and a span of one metre, on which
its lift per metre is the load.

Open **Shapes to try** to vary thickness, camber and flap angle. In water
**All flaps ±** moves the flap of every condition by the same angle.
A zero variation holds that input fixed. The search compares the centre and
both extremes of each range. The build tolerance varies the thickness again
for each candidate. **Explore** starts once, **Design** starts twice and
**Verify** starts three times. The engine can retry eligible failures. Inspect
the recorded attempts, load error and pressure or transition margin for the
limiting point. A failed, incomplete or uncertain point can exclude a shape.
Stopping a search discards its unfinished ranking.

In water, **Angle ±** is the change of angle that the section must stand, from
waves or steering. It starts at 0.5°. The search finds the angle that gives the
lift, then solves out to that much below and above it, in steps of at most
0.5°, at the same speed and depth. The margin is the lowest of them all, and a
shape fails if any of them fails, has no solution, or stalls (the lift hardly
follows the angle any more). **Room** gives how far the angle can move each way
before the margin falls to **Cp allowance**, on straight lines between the
angles solved. The sign ≥ means that no limit was met that far; in the CSV file
the limit is then empty, and **reason** says whether a stall ended the range.
Drag stays the drag at the required lift. Zero turns this check off. A water
study saved before this input existed opens with zero.

Each point is solved again with finer panels, at the angle that gives the lift
and, on each side, at the angle with the lowest pressure margin. A shape is not
shortlisted if the lift changes by more than 2% (**Lift depends on the
panels**), if the finer pressure misses the limit (**Below band** or
**Sensitive with finer panels**), or if JXfoil finds no solution there. In air
only the lift is checked. The lift depends on the panels where the tail closes
steeply and the layer separates, as on the library's hydrofoil outlines, which
are rarely shortlisted for this reason. It also happens on some flapped sections
and where the flow stagnates close to a trip. Check such a section with the
low-speed CFD solver.

The shortlist groups eligible designs within 2% of the lowest worst drag per
metre. Treat them as tied at screening precision. JXfoil uses incompressible
flow and matched lift here. A pressure margin screens the risk of cavitation.
It cannot predict vapour volume, erosion, ventilation or full-boat performance.
Numerical agreement alone cannot establish physical accuracy.

Use **Use in Airfoil Lab** for the nominal coordinates. Copying Reynolds number
and angle also turns off the angle sweep. Recheck Mach, trip, chord and solver
settings. A fitted editable outline needs another analysis. Use DAT for the
sampled coordinates or STEP for CAD. A saved Lab study includes the design
brief. The Design JSON preserves the calculated snapshot and restores its
inputs for a fresh run. The CSV includes rejected samples.

**Recheck in JXfoil** copies a selected nominal outline into the Lab with the
calculated angle, Reynolds number, Ncrit 9, zero Mach and the requested trips.
The run checks the supplied angle. Compare its resulting lift with the required
lift before using a pressure margin. The DAT importer normalizes coordinates,
which can matter for deflected profiles.

### Reviewing 2D results

In Flow, choose **Prescribed trips** for a JXfoil case. When comparing with
another solver, use **Apply both trips to JXfoil too** to request the same
two locations. Each must be greater than zero and at most one chord. One
leaves the face free. The explicit route starts each angle independently.
A natural transition can occur earlier. The results list flags a transition
later than requested by over 0.00001 chord. Coordinates and strip activity
matter near the stagnation point. Default JXfoil runs keep their original
natural transition and initialization behavior.

In a compressible sweep, or a low-speed sweep with the time march,
**Reuse only qualified steady solutions** permits
the previous angle to offer its saved state after a steady, qualified result
with finite loads and positive drag. A failed, missing or transient point
resets the next angle to a cold start. Existing worker checks can still
refuse a checkpoint. Explicit first starts and cold Newton runs retain their
own rules.

In Results, **Check computed points** lists native status, diagnostic warnings
and a CSV export. For steady flows the pressure integral over the shared
sampled chord is compared with CL cos(alpha) + CD sin(alpha). Review a gap
greater than the larger of 0.02 and 5% of the absolute normal coefficient.
Shear, missing edges and sample spacing can contribute. A pressure curve needs
eight finite samples per face, coverage from 0.02 to 0.98 chord, distinct
abscissae and gaps at most 0.1 chord. A snapshot cannot verify a time mean.

JXfoil's projected panels can contain inviscid fill. The separate viscous
station check warns about limited coverage even when the plot is complete.
XFOIL needs a fresh matching polar and 240 pressure records. Adjacent tied
nose locations on an otherwise monotone contour retain their own pressures.
For a two-block Species calculation, inspect the retry count, accepted steps,
interface flux and mass balances as well as physical duration. These checks
help identify suspect points. They do not certify convergence, stall,
cavitation onset or agreement with measured data.

For free-fluid Species water with a finite trailing edge, **Water time-step
factor** adjusts the initial proposal relative to the source, viscous and
SST limits. It accepts 0.5 to 1 and defaults to 0.99. If a run repeatedly
shortens its steps, compare 0.90 at the same physical duration. The later
stage checks remain active. Fewer attempts alone cannot establish a faster
or more accurate solution.

With no local catalog, the general search remains available. The optional
catalog and its matching checksum live under the configured private root in
`apps/airfoil_web/engineering/`. Local examples, reference measurements and
stored range comparisons appear only when that catalog loads. Keep studies
and exports containing local geometry or measurements private.

## Workflow

Choose the **Solver** first. Its selector stays above the setup steps, and every
step then shows only the inputs that solver uses. Low-speed 2D CFD is the
default; the others are Compressible CFD, Species / cavitation CFD, LBM 3D,
JXfoil, XFOIL and four comparison runs.

The tab row is the order of work:

1. **Airfoil**: open an XFOIL `.dat` file, pick a built-in section, or draw one
   in the [NURBS designer](#nurbs-section-designer). The
   optional Gurney flap is here (low-speed CFD and LBM 3D).
2. **Flow**: Reynolds number and angle, Mach where the solver uses it, and the
   alpha sweep.
3. **Mesh**: the mesh resolution, then **Create mesh**, which builds and shows
   the mesh that Run will use. A panel method has no Mesh step.
4. **Solver settings**: the method, the GPU switch and the stopping limits.
5. **Run and outputs**: the saved files, then **Run analysis**. Run, Cancel and
   the progress also stay below every step.
6. **Results**: the saved result and its exported files. The result views
   appear when the corresponding fields, surface data, histories or logs
   exist; a polar needs more than one angle.

**Study** (new, open, save and the saved-run list), **Display** (palette, grid
and probe), **Validation** (published comparison cases) and **Help** follow a
separator. There are no top-menu flyouts.

Each control has one location. Flow, Mesh, Solver settings and Run and outputs
each have one **Advanced** group for rarely needed settings: freestream
turbulence and air viscosity; trailing-edge thickness and
streamline alignment; steady limits, statistics block, RK weights, mass ceiling
and SFD precision; history cadence, snapshot interval, reports and renders. A group
is closed by default and opens when a loaded study, saved job or preset uses a
setting in it. There is one mesh resolution control per solver family, in Mesh;
Create mesh and Run both send it.

The mesh topology follows the section and is not a choice. A finite (blunt)
trailing edge, native or set by the trailing-edge thickness, is meshed C+H; a
closed (sharp) one is a single C block. The section is never closed or given a
base fan to fit a mesh. The Species free-fluid domain (water or air) on a finite
trailing edge runs the two-block Species pair on the same C+H mesh, in physical
time; water in the tunnel is C+H too. Two Species requests still have one C
block only and are refused on a finite trailing edge with that reason: air in
the tunnel, and the steady air iteration (select Physical time, or the
Compressible solver for a steady result).

Options that earlier versions offered are gone from the page and the server:
the mesh profile choice, the single-block base-fan (A+) topology, the base-face
count, implicit residual smoothing, the choice of the eddy viscosity at a blunt
base, the uniform A+ profiles, the three research implicit methods and their
settings, the coarse low-speed mesh and the explicit low-speed topology. A run
request that names one of them with the
value the app now always uses (`cfd_te_topology="auto"`,
`cfd_mesh="aplus_nested_refined"`, `lowspeed_topology="auto"`, a `false`
switch) is accepted and the key is dropped. Any other value is refused with a
message that names the key and the value; nothing is run as something else. A
saved study always opens: options that are gone are left out of its setup, and
the study's status line names them.

The small **i** buttons open contextual help using the mouse or keyboard;
controls also have hover tooltips. Help lists the steps above and opens the
workflow help. Mac supports JXfoil and result viewing; CUDA backends require
Windows or Linux with compatible NVIDIA hardware.

The app includes JXfoil, compressible C and C+H meshes, the conservative
Species path, low speed pressure based CFD, and LBM 3D. XFOIL executable runs
require `AIRFOIL_XFOIL_EXE`. RAE 2822 and ONERA OAT15A geometry and measured Cp
are bundled; they work offline in a fresh installation.

## Control surfaces

**Control surface** in the airfoil step turns the rear part of any section about a
hinge, as an aileron, an elevator, a rudder or a plain flap does; the gap is sealed.
Low-speed CFD, JXfoil and XFOIL take it, and all three get the same outline, built once
by the server. In a request it is `airfoil.control` with

| Key | Meaning | Limits |
| --- | --- | --- |
| `hinge` | station of the hinge, in chords | 0.4 to 0.95, 0.75 if left out |
| `angle_deg` | deflection, trailing edge down positive | within 60 degrees |
| `height` | where the hinge lies between the lower (0) and the upper surface (1) | 0.5 if left out; at most 0.9 with the trailing edge down, at least 0.1 with it up |

The control turns as a rigid body. On the side that opens, its nose is a circle about the
hinge that touches the surface where the perpendicular from the hinge meets it. Its radius
of curvature there is the hinge's distance from that surface: 3.14 % of the chord on
both sides of a NACA 2412 with the hinge at 0.75 and midway. Turning carries the nose
along itself, and the part that comes into view closes the opening side without a corner.
On the other side the control moves into the fixed part, and the outline has one corner,
of the angle turned or, with the hinge near a surface, about that angle. The plot shows
the hinge and the nose inside the section, the note under the settings gives the radius,
and the run's log records both.

With the hinge off the middle the two radii differ. When the surface nearer the hinge is
the one that opens, the larger nose of the other side can come out through that surface at
larger angles and then has to be cut back; the note says so when it does.

The nose that comes into view is always round. A hinge on the surface that opens would leave
a corner there instead, so a hinge nearer to that surface than a tenth of its distances from
both is refused. `Lower side` and `Upper side` on the page put it at 0.1 and 0.9, where the
nose is round both ways. A hinge on the surface that closes (`height` 0 with the trailing
edge down, 1 with it up) is accepted.

The outline has close points on both sides of its corner, so that the smooth curve which
the solvers draw through it stays within 0.001 % of the chord of the exact shape (within
0.002 % below one degree, where no close points are added). A corner
that the section itself already has is as sharp as its own points make it. The low-speed
mesh has a wall node on every such corner of more than 3 degrees. JXfoil lays its straight
panels along the curve without regard to the corner, and they cut it by up to 0.06 % of the
chord at 40 degrees, a little more on a very thick section or beyond that angle.

The low-speed mesh is finer at the hinge, and finer still on a small nose: its shortest
cell is a twentieth of the radius, but not under a quarter of the interval at the hinge.
The mesh lines leave the turned control and its wake at right angles. Standard meshes of
six sections with the hinge at 0.4 to 0.95 pass every mesh check at 20, 30 and 40 degrees
either way. Of 63 Fine meshes (hinge at 0.6 to 0.9, angles of -30, 20 and 40 degrees) one
fails: the RAE 2822 with the hinge at 0.9 and 40 degrees. With the hinge further aft Fine
meshes fail at 40 degrees more often, and larger angles usually fail a check. A Standard or
Fine mesh that fails one is not run, whatever the trailing edge.

Chord, incidence and moment reference stay those of the section itself. Beyond about 15
degrees the flow often leaves the control. The largest lift is too high with the control
neutral as well as deflected: on three sections tested in wind tunnels by 28, 14 or more and
48 % or more at neutral, and by 9 to 41 % at 20 degrees. The gain in largest lift from the
control can err either way: on the 65(2)-415 it was 13 % too high at 20 degrees and 47 % at
10, on the GA(W)-1 at least 13 % too low at 20. Read a control sweep as a comparison between
shapes, not as a prediction of the largest lift or of the exact gain.

## Studies

Choose **Airfoil → XFOIL coordinate file (.dat)** to open a local
coordinate file with the system file picker. Plain or titled XFOIL contours and
the two-surface count format are supported. Points are ordered from the trailing
edge around the leading edge and back. Import normalizes the chord to one and
places the leading edge at the origin. Invalid rows are reported with their line
number. Save the study to embed the coordinates; reopening needs no original
file or network connection.

Automatic topology retains the imported section: a finite trailing-edge gap
uses native C+H and a closed edge uses sharp C. A low-speed Gurney flap requires
finite trailing-edge coordinates. A closed-edge flap case is refused; provide
the measured finite-edge section rather than adding an artificial gap.

**Cancel run** requests a stop for the active job. The status stays Cancelling
while the current operation finishes and saved fields are written, then becomes
Cancelled. Completed points, recorded fields, checkpoints and logs remain
available. Reopening a running or cancelling job reattaches its progress. The
HTTP equivalent is `POST /api/jobs/{id}/cancel`; polling the normal job endpoint
continues until `cancelled`.

API clients may set `flow.lowspeed_initial_job_id` to a terminal low-speed job's
UUID to offer its saved flow as a **checked initial guess** for the first angle.
The server chooses the closest compatible saved point within 2.5 degrees and
checks source geometry, mesh/baffle settings, Reynolds number, freestream
turbulence and solver source. Only checkpoints confined to that job's generated
results are accepted. Missing or incompatible states are refused; a worker's
cold fallback is not accepted. Results record the source job and checkpoint hash.
Pseudo-time and step count reset under the ordinary warm-start policy. This is
separate from exact native `.pbrestart` continuation in the command-line driver.
API revision 25 advertises this capability as `lowspeed_initial_flow.checked_job_seed`.

Use **Study → New study / Open study / Save study / Save study as**. Open
offers recent Airfoil studies and a native system file picker. Save reuses the
opened filename; Save As chooses a different folder or name. Ctrl+S, Ctrl+Shift+S
and Ctrl+O provide the corresponding shortcuts. Unsaved changes are marked `*`;
the app offers Save, Discard or Cancel before replacing the current setup.

A study stores the request the page built and a snapshot of its controls. On
opening, a saved value that a selector no longer offers leaves that selector at
its default; the page adds no option for it and sends no key that it has no
control for. The hinge of a control surface is the exception: its height is kept, and
**Hinge at** lists it while the case is open. Where it lay on the surface that opens,
or too close to it, a study opens with it moved to the nearest height that gives a
round nose, and a note says so. The outline with the control turned is made again
from the section and the control; coordinates of another shape are refused.

## NURBS section designer

Choose **Airfoil → NURBS designer** to draw a section as one curve and run it
with any solver. The curve is the one the adjoint optimiser designs with: a
clamped B-spline (a NURBS curve with unit weights) from the lower trailing edge
round the nose to the upper trailing edge, with its knots on 0 to 1.

The designer starts from the section that was selected before it, fitted with
order 5 and 15 control points. The setup panel can also fit a NACA four-digit
section or open a saved definition (`.nurbs.json`). The **Designer** tab shows
the outline, its control polygon and knots, the curvature comb, and below it
the curvature against arc length. Both update while a point or a knot moves.

| To do this | Do this |
| --- | --- |
| Move a control point | Drag it. Shift moves it along the curve normal; the arrow keys nudge the selected point; its coordinates can be typed in the setup panel. |
| Move a knot | Drag its diamond along the outline, or its handle in the curvature chart. The shape is refitted on the moved knots. |
| Add a knot | Double-click the outline. The shape does not change. |
| Remove a knot | Right-click it, or select it and press Delete. The message reports how far the shape moved. |
| Change the order | **Order** (3 to 10) refits the shape on the same knots. |
| Change the number of knots | **Control points** or **Interior knots** refit the shape with the optimiser's knot spacing, clustered at the nose by **Nose knot growth ratio**. |
| Close or open the trailing edge | Clear or tick **Open trailing edge** and give the thickness in chords. The aft part of both surfaces is moved by a wedge; the nose is unchanged. |
| Undo, redo, start again | Ctrl+Z, Ctrl+Y, **Reset**. |
| Change the view | Wheel zooms, dragging empty space pans, **Fit**, **LE** and **TE** frame the section, the nose and the trailing edge. |

The curvature is shown times the chord. The comb's default mapping is
logarithmic, so that the nose and the flat aft surfaces can be read together;
**Linear** with a typed scale is the alternative.

The design is applied a moment after each edit: the server brings it to unit
chord with the leading edge at the origin, checks the outline, and returns 401
points. That section goes to the solvers as a coordinate source that also
carries its definition, so a saved study reopens in the designer with the same
knots and control points. An outline that crosses itself is refused with the
reason, and Run stays blocked until the design is valid again.

**Export** writes the design under its name: STEP (AP214) and IGES (5.3) for
CAD, the definition as JSON, and the coordinates as an XFOIL `.dat` file. STEP
and IGES are scaled to **Chord (mm)**. With **Span (mm)** at zero they hold the
section curve, with the trailing-edge base as a line when the edge is open;
with a span they hold the extruded wing, a closed solid in STEP and its
surfaces without end caps in IGES. The curve in the files is the exact
B-spline, not a polyline.

The definition file is the hand-off to the adjoint optimiser, whose iterations
store the same degree, knots and control points. The optimiser needs order 5 or
higher and a closed trailing edge.

The routes are `POST /api/airfoil/nurbs/fit`, `trailing-edge`, `apply` and
`export`; `tools/tests/airfoil_nurbs.jl` checks the curve, the fits, the files
and the routes.

## Low-speed steady solution

The low-speed solver reaches the steady flow in one of two ways, selected by
**Solution method** in the Advanced group (request key `lowspeed_march`):

- **Steady mode** (`steady`, the default): coupled pseudo-steps with a local
  step size, its own turbulence step and convergence acceleration, started from
  the solution on the mesh with every second line where that mesh has at least
  15,000 cells (above 100,000 cells that mesh starts in the same way). Behind a blunt edge or a Gurney flap the step has a lower limit
  of 0.3 of the edge or flap height over the flow speed, so that it does not
  follow the vortex shedding.
- **Time march** (`time`): the earlier backward-Euler march with a step of at
  most 0.25 c/U, kept for comparison.

Both solve the same equations on the same mesh and stop at the same limits:
1e-6 for momentum, 1e-7 for the turbulence equations and 1e-6 for the
circulation. Nearly constant force coefficients alone do not pass the stop. On
NACA 0012 at 14 degrees and Re 6 million (73,728 cells, same GPU) the steady
mode took 134 s including the program start, and the time march 1,674 s; lift
and drag agreed to seven digits. This is a measure of speed, not a validation.

A steady solution need not exist near stall or behind a thick edge. The run
then ends without a steady stop and says so.

The C+H mesh takes trailing edges up to about 3 % of the chord. Above 0.6 % the
wake gets 72 cells instead of 64 (before the subdivision), so that neighbouring
cells still differ by less than the mesh check's 20 %.

**Boundary layer** in the Advanced flow group (request key
`lowspeed_transition`):

- **Laminar up to predicted transition** (`predicted`, the default): on each side
  the layer is laminar up to a point that the solver finds from its own surface
  pressure while it converges, with XFOIL's laminar boundary layer and e^N
  method. On a section with a deflected control it also reads, from the start,
  where its own wall friction turns backwards; elsewhere only if the solution
  stops converging without it, or its start on the coarsened mesh ends with a
  transition point that does not agree with the flow. The result says so. It is
  transition at the given Ncrit (`ncrit`, 9 by default), or 0.9 of the chord if
  that comes first. Where the laminar layer separates before, it
  stays laminar for a short way in which the disturbances grow on, and the result
  names both points. The points are in the result's notes and diagnostics. Gurney
  flaps are allowed.
- **Turbulent from the nose** (`turbulent`): the turbulence model acts on the
  whole section. A time march always runs this way.

The first is for a smooth surface; choose the second for a rough, dirty or
tripped one. A result names its choice. Studies saved before this default ran
turbulent from the nose, and they reopen that way.

Ncrit stands for the disturbances of the stream: 9 for a very quiet one, less
for a noisier one. Measured transition is matched to about 0.01 of the chord on
average by 5 in Langley's low-turbulence tunnel (NLF(1)-0416, NASA TP-1861, Re 2
to 4 million) and by 6 in the NPL tunnel (NACA 0012, ARC R&M 3726, Re 2.9
million); 9 puts it 0.04 to 0.06 of the chord too far back in both.

Against wind tunnels with smooth sections, Standard mesh, mean drag error:

| Measurements | Turbulent from the nose | Laminar up to predicted transition |
|---|---|---|
| NACA 0012, Ladson, NASA TM 4074: 0, 10 and 15 degrees, Re 2 to 9 million, `ncrit` 5 | 21 % | 9.2 % (14.6 % at 9) |
| NLF(1)-0416, Somers, NASA TP-1861: ten angles from -4 to 13 degrees, Re 4 million, `ncrit` 5 | 38 % | 3.0 % |

Limits of the predicted transition:

- Lift reads 0.02 to 0.04 too high on the NLF(1)-0416, and up to 0.08 too high on
  the NACA 0012 near stall, where a turbulent layer is closer in lift (0.04).
- In the NPL tunnel (NACA 0012) the computed drag is 11 to 20 % below the measured
  one at the same lift. The two tunnels differ from each other as well.
- Where the layer is about to separate at the nose, the transition point can move a
  long way within a small change of angle. On the NACA 0006 at Re 1 million it
  jumps from 0.10 to 0.03 of the chord near 2.78 degrees, and the drag by 1.3 %. On
  the NACA 0009 at Re 300,000 it moves from 0.21 to 0.08 between 4.20 and 4.32
  degrees, and the drag rises by 16 %; a run in between may not settle.
- Below a Reynolds number of about 500,000 the laminar flow leaves the wall in
  long bubbles, and the run may not settle; the result then says so. Between
  500,000 and one million it can take several times longer.

**Largest lift.** The note under the lift curves names the largest lift of the settled
angles, the angles that did not settle, and what a wind tunnel would probably measure.
It also says how far lift and drag below the stall, and the largest lift of the panel
method, usually lie from a tunnel. These numbers come from the comparisons in
[Validation](../../Validation/ERROR_BANDS.md), by setting: predicted transition or
turbulent from the nose, with or without the change below, Reynolds number and thickness.
A control, a Gurney flap or a setting that was compared too little gets no range. The
turbulence model lets the flow leave the wall too late, so near the stall the lift is too
high: with predicted transition by 9 to 22 % at the largest lift of six sections measured
in wind tunnels; turbulent from the nose by 13 % on one section and not at all on another. The request key `lowspeed_separation` = `corrected` (API
only; `standard` is the default) switches on the change that Griffin et al. (2026,
arXiv 2610.33268) make to the model. Here it acts only over the section, not behind its
trailing edge, where it kept a section with a thick edge from settling; the paper
has no such limit. Largest settled lift, smooth surface, predicted transition (NACA
0012: grit strips at 5 % of the chord), Standard mesh. The table was computed before
that limit. S814 and NACA 4412 were computed again with it: the largest lift stays at
the same angle and rises by 0.2 % and 0.5 %.

| | Measured | `standard` | `corrected` |
|---|---|---|---|
| NLF(1)-0416, Re 4 million (NASA TP-1861) | 1.77 at 14.2° | 1.92 at 16° (+9 %) | 1.68 at 13° (-5 %) |
| NACA 4412, Re 3 million (NACA TR 824) | 1.52 at 13.1° | 1.85 at 17° (+21 %) | 1.51 at 14° (-1 %) |
| NACA 0012, Re 6 million, grit (NASA TM 4074) | 1.62 at 17.1° | 1.81 at 20°, the last angle run (+12 %) | 1.70 at 18° (+5 %) |
| S814, Re 1.5 million (NREL/SR-440-6919) | 1.32 at 10.8° | 1.61 at 15° (+22 %) | 1.29 at 11° (-3 %) |
| S805, Re 1 million (NREL/SR-440-6917) | 1.19 at 14.2° | 1.36 at 13° (+14 %) | 1.17 at 14° (-2 %) |
| NACA 63(3)-618, Re 1.5 million (Alber et al. 2022) | 1.42 at 10.5° | 1.60 at 15° (+12 %) | 1.32 at 12° (-7 %) |

On average `corrected` is 3.7 % off and `standard` 15.1 %. It is still not the default:
- At Coles and Wadcock's point (NACA 4412, Re 1.52 million, 13.87°, transition fixed
  near the nose) the measured lift is 1.67; `corrected` gives 1.37 (18 % low),
  `standard` 1.65 (1 % low).
- The tunnels differ by a tenth on that section: with 1.67 as the largest lift in place
  of the table's 1.52, the 1.51 of `corrected` is 10 % low. The Fine mesh gives no
  more, and the angle of the largest lift did not settle on it.
- Beyond the largest lift neither setting follows the measured fall of the lift.
- Near the stall the flow can settle on either of two answers about 1 % apart,
  depending on the angle it was started from. Go up one degree at a time.

So run both settings and read them as a range, not as limits. The measured largest
lift lies between them on five of the six sections; on the NACA 0012 both are too
high, and at Coles and Wadcock's point both are too low.

**Fine** on a sharp trailing edge has 127,232 cells (640 along the section, 142
normal, first wall spacing 1e-6 c); on a blunt one it subdivides the Standard
C+H mesh once more, to 700,416 cells. On an RTX 3080 the sharp one took about
two minutes at 4 degrees, and the blunt one 31 minutes (NACA 4412 with a 1 %
flap, 4 degrees), against two to three minutes an angle on Standard.

**How good Fine is** (sharp edge, read on 2 January 2027 against a mesh of the same
kind 1.5 times finer each way). Thirteen flows were run on both. On five the finer mesh
did not settle, among them the one with a flap and those nearest the largest lift, so
nothing is said about such flows. On seven of the other eight the lift agrees within
0.11 %. The drag is 0.1 to 0.9 % higher than on the finer mesh where the flow is
turbulent from the nose, and 1.0 to 2.9 % higher on laminar sections. (At three
conditions of a hydrofoil, read separately, it is 0.1 % lower.) The finer mesh has an
error of its own: on the one laminar flow that was run on a still finer one, Fine is an
estimated 3.3 % too high in all. So a gain of 3 % in the drag of a laminar section is
not shown by one Fine run each. On the eighth flow, the S805 at 6 degrees, Fine came to
rest at another answer than the finer mesh, with 6 % less lift, because it put
transition on the lower side elsewhere.

Advanced API keys: `lowspeed_cpl_au` (preconditioner factor; the steady mode
otherwise takes it from the number of cells) and `lowspeed_cpl_restart` (1 to
120) apply to both methods. The loads do not depend on them. `lowspeed_cpl_maxit`
(1 to 10000), `lowspeed_turb_step_relax` and `lowspeed_start` (`ramp` or
`projection`, blunt edges only) belong to the time march: a request with one of
them and no `lowspeed_march` is a time march, and the steady mode refuses them.
A `lowspeed_` name that is not an option is refused as well. The values used are
recorded in `input.toml` and in the solver's receipt.

The page selects the GPU when the machine has one. An API request runs on the
CPU unless it says `lowspeed_gpu=true`. A run on the GPU waits while another
solver holds it, for at most an hour (`AIRFOIL_GPU_LOCK_MAX_WAIT`, in seconds);
to go ahead on the CPU, cancel it and clear **Run on GPU**. The first GPU run
after an installation or an update of the solver also compiles the solver for
the GPU, about two minutes longer; later runs find it ready.

In a sweep, one process runs all angles, so the solver is loaded and compiled
once. In the steady mode the first two angles start fresh. Each later one
starts from the straight line through the solutions of the two angles before
it, for steps of up to 4 degrees. If it does not reach a steady solution that
way, it is computed again from a fresh start and the first attempt's files go
to `trend_start` in the angle's folder. After an angle without a steady
solution the next two start fresh. This holds for **Turbulent from the nose**.
With **Laminar up to predicted transition**, the default, every angle starts
fresh, because the laminar part ends at another point at each angle. The loads
are those of single runs as long as the steady flow is unique; close to the stall there can be more than one,
and a sweep then follows the angles before. After 20 minutes on the GPU a
sweep pauses for 90 seconds, so that other GPU jobs get a turn.

In the time march an angle starts from the previous one only if that one
passed its steady checks; `guarded_warm_start=false` offers any saved state.

The former acceleration switch (`rans_acceleration`) is gone from every solver.

## Published comparison cases

Selecting RAE 2822 applies **AGARD Case 9 corrected free-air conditions**:
M=0.734, Re=6.5 million, alpha=2.79°, trips at 0.03c, constant dynamic viscosity.
Results also offers RAE Case 6. The RAE 2822 section has a closed trailing edge,
so both cases run on the single C block with their prescribed trips and
viscosity law.

Selecting ONERA OAT15A applies the DPW conditions: M=0.73, Re=3 million, trips
at 0.07c on both sides, Sutherland viscosity at 271 K, at alpha 2.5°, 3.0° and
3.1° (steady) and 3.25°, 3.5° and 3.9° (physical time, 100 CTU with 20 CTU of
burn-in). The section has a finite trailing edge, so these cases run on the
two-block C+H mesh.

The compressible C+H driver has three options beside its default (steady,
fully turbulent SST, Sutherland air viscosity):

- Prescribed trips (`trip_upper`, `trip_lower`, per side; 0 or the Native
  transition setting: none). Both SST productions are zero ahead of the trip
  station of each side, rise linearly over 0.02c and are unchanged behind it,
  as in the single-block solver. The strip block behind the base has no trip.
  The result records the trips applied and the surface faces they made laminar.
- Viscosity law (`cfd_viscosity_model`): constant dynamic in the gas stresses
  and heat flux and in the SST diffusion, blending functions and wall omega, as
  Sutherland is, or constant kinematic.
- Physical time (`cfd_time_mode="physical"`): one global timestep for both
  blocks, started from the freestream. The run ends at `cfd_duration_ctu` or at
  the step limit; forces are sampled at least every `cfd_force_sample_dt_ctu`
  and their means after `cfd_burnin_ctu` are reported with their sampling
  status. The Cp and the fields are those of the final instant; no time-mean
  Cp is computed. The timestep is the explicit stability limit of the smallest
  cell: on a wall-resolved mesh at the OAT15A conditions it is of the order of
  1e-7 CTU, so the step limit ends such a run long before its duration.

These options have unit tests and short CPU runs behind them, not a converged
or a GPU validation run.

Presets clear previous sweeps, flaps and trailing-edge overrides. Experimental curves appear immediately in
Results, independently of CFD jobs. Edited conditions are labelled as different;
Apply published case restores them. CFD convergence and mesh/time independence
remain separate checks. Sources, tunnel corrections and ONERA redistribution
conditions are documented in [data/references](data/references/README.md) and
linked next to the plots.

Airfoil Lab's LBM 3D path offers D3Q27 + cumulant or D3Q39 + entropic from its
pinned solver snapshot. D3Q27 uses the fixed low-Mach carrier and supports
periodic-Y AMR. D3Q39 takes the Mach input (0.01 to 1.6), enables compressible
thermal flow, accepts up to 7 periodic-Y AMR levels when domain and memory allow, and uses legacy mirror-slip top
and bottom walls. Both paths are development only and are not validated for
airfoils. D3Q19 remains retired pending a separate solver review.
The optional VRAM target mode chooses the densest 8-cell increment of finest
cells per chord whose conservative pre-build estimate fits the selected
percentage of currently available VRAM. The GUI shows the resolved GB value. Create
mesh reports the resolved geometry estimate and refuses it if it exceeds the
  target; the ceiling follows detected free VRAM with a device reserve.

Run and outputs selects applicable VTK/native fields, images and CSV files,
an optional results parent folder, HTML reports, Makie PNG/SVG/PDF charts, and LBM 3D PNG
renders. A unique job folder preserves existing files. The display interval
controls solver output in iterations. LBM follows the exact requested cadence;
both low-speed paths save periodic full fields by elapsed wall time and final
fields when they stop, while history respects its own interval. JXfoil and
XFOIL publish results per completed operating point. The GUI
explains the selected backend's capabilities. Makie uses its own environment in
`tools/postprocess`.

The default C+H Standard mesh uses curvature aware leading edge spacing. Mesh
quality and solver convergence are reported with each result.
The sharp C mesh also concentrates surface columns near the leading edge in
Standard, Fine, and Very Fine. The low-speed sharp Standard profile uses 384
surface cells, 128 remapped wall-normal cells, and a 7e-6 chord first wall
spacing. The low-speed mesh choice is Standard, the recommended profile for the
detected trailing edge. The low-speed native C+H Standard profile has about
175,000 cells for NACA 0012/4412; Fine subdivides it once more, with four times
as many cells. On a sharp trailing edge Fine is a mesh of its own with 127,232
cells. The native C+H route retains the
same host mesh with and without a flap. The C+H starting flow
and base turbulence treatment (Advanced group of Solver settings) are sent only
when the section runs on C+H. The app reports the
audit for every generated section. A quality pass does not establish grid
independence or stall accuracy.
The pressure worker writes `rejection_history.csv` with the accepted step,
time step, and cumulative rejection counts by reason. A checked warm start
that changes incidence by at least 1.5 degrees begins at a small time step;
normal step growth resumes after accepted steps. The full steady residuals,
not stable-looking force coefficients, decide whether a polar point converged.

## Plots and validation studies

Results, Polar and Diagnostics expand their charts to the available viewport.
Each chart offers **Export SVG**, including its current zoom and legend. The
shared **Grid** and **Probe values** controls enable coordinate lines and
nearest-sample interrogation. Results displays CL, CD and CM about `(0.25c, 0)`;
this specified reference point is not an inferred aerodynamic center.
Incomplete CFD surface distributions and polar points remain visible with their
convergence status, including experimental overlays.

The **Validation** tab loads RAE 2822 Case 9 or
the NACA 0012 pressure-solver stall sweep (10–18 degrees, every 2 degrees).
References appear without requiring a solver run. The NACA comparison uses
Ladson's tripped CL/CD data; its incompressible, fully turbulent approximation
and geometry differences are documented with the data. Save each setup as a
study to retain its conditions, result link, palette and field limits.

Numeric flow fields use the Boxer palettes and editable automatic/manual
limits. The legend offers numeric limits, sliders, palette selection and
collapse. **Mach = 1** draws a black sonic contour on compressible 2D fields.

The compressible single-block mesher reduces tangential drift in near-body columns,
fading smoothly into the outer mesh. It preserves the wall, first eight cell
rows, wake, trailing-edge neighborhood and outer boundary. Quality checks
reduce the correction or retain the parent mesh if necessary. Metadata records
the applied correction; an improved shape alone does not establish accuracy.

The single-block mesh also adds smoothly graded normal rows through the off-wall
shock envelope. Fine uses a nominal 0.004-chord height cap through 0.65 chord
from the surface, followed by gradual growth to the far field. The first twelve
wall layers and the wall/outer contours remain exact. This increases the total
cell count (about 2.5–2.7 times for the Fine RAE example). Mesh metadata
records the actual row count, cap and any quality fallback. Both upper and lower
sides share one row map to keep the nose and trailing-edge joins continuous.

Field colors and sonic contours use bilinear interpolation on the original
sample quadrilaterals. This removes the artificial display diagonal without
averaging CFD samples or changing the saved solution. It cannot repair an
under-resolved or unconverged simulation; existing studies retain their old grids.
The Mach-one contour waits for the full-resolution field instead of using the
decimated preview. Loading failures appear beside the field with a retry button.

Steady GPU runs use Float64 damping filters by default. After the loads settle,
damping is tapered off and convergence windows restart on the undamped
equations. Force stationarity is reported separately from continuity success.
An already small initial residual need not decrease by an arbitrary additional
ratio. Absolute median and maximum residual limits, signed mass balance and
force checks remain active; relative reduction and plateau ratios are diagnostics.
Snapshot output is controlled by wall time (default ten minutes), independently
of iteration-history updates. Final fields are retained even without convergence.

## Steady solution methods

For **Compressible CFD**, choose **Steady pseudo-time** and the **Steady
solution method** in Solver settings. There are two: the standard explicit
iteration and Implicit Newton (CPU, development, below). The request key is
`rans_method` with `standard` or `newton`; any other name is refused.

Diagnostics separates stable loads from settled equations. Full fields and
surface Cp remain available after an incomplete run. Checked restart files
require matching mesh, physical settings and solver source, including
reconstruction, metrics and the velocity lattice; checkpoints without those
source identities are refused and start cold.

### Implicit Newton (CPU) on the marched mesh

Development result, not validated. For **Compressible CFD** in **Steady
pseudo-time**, the **Steady solution method** entry **Implicit Newton (CPU)**
(`rans_method="newton"`) runs the pseudo-transient Newton–Krylov march of
`src/compressible/cmesh_steady_newton_ka.jl` with SST, on the CPU in Float64,
whatever the GPU switch says.

- Mesh: always the marched regular mesh (`src/cmesh/cmesh_marched.jl`), which no
  other method uses; the request names the method only. Sizes (surface, wake per side, wall-normal cells):
  standard 768 × 128 × 96, fine 1152 × 192 × 128, very fine 1536 × 256 × 160.
  The wall spacing follows the Reynolds number as in the other compressible
  meshes. Create mesh shows the mesh of the run.
- Mesh report: the page states the geometric check that passed (positive cell
  areas; for one block also convex cells) and names every CMeshQualityV1 air
  threshold the mesh lies outside, with the measured value and the limit. These
  thresholds are the ones reported for the app's single C block and
  C+H mesh; for the marched mesh they are comparative and refuse nothing.
- Page: the method is chosen in Solver settings. The GPU switch, smart stop, RK
  weights, scaled mass ceiling, SFD precision and streamline alignment do not
  apply to it; they are hidden and not sent.
- Topology follows the section after the usual conditioning (including
  `cfd_te_thickness`): a closed trailing edge runs one C block, a finite one
  runs two blocks (C+H, the base is a wall of the strip block). The equation
  NACA four-digit sections have a finite trailing edge.
- Start: cold at every angle, three mesh levels (every fourth node, every
  second node, all nodes). No checkpoint is read or written.
- Steps: `cfd_steps` limits the fine level, at most 600, the default;
  each coarse level takes at most 200.
- Transition: forced trips on the surface (`trip_upper`, `trip_lower`, the
  app's defaults when absent); the strip behind a finite base has no trip.
  Viscosity: Sutherland (the default), constant dynamic or constant kinematic. Constant
  kinematic is covered by the method's small tests only.
- Face flux: the low-Mach kinetic flux `lowmach_shear` with shear floor 0.15 on
  the fine level and 0.3 on the two coarse ones, which only provide its start.
  The solver library's own default is the half-range flux; the app starts the
  worker with the flux it names, and the worker refuses to run with another
  one. `kinetic_flux` and `kinetic_shear_floor` are in `result.toml` and in the
  point's diagnostics.
- History: one row every second step with a single counter over the three
  levels. The plotted residual is the RMS continuity residual divided by the
  freestream density; `residual_l2` is the largest of the four flow-equation
  RMS residuals and `residual_linf` the larger of the k and omega RMS
  residuals (the march computes no maximum norm). `newton_history.csv` holds
  all six, the mesh level, the CFL and the linear iterations of every row.
  The history interval of the output settings does not thin these rows.
- Status: a point is **completed** only when, on the fine level, CL and CD have
  settled (relative span below 1e-4 over 20 steps) and the largest of the four
  flow-equation residuals has fallen below 1e-6 of its value on the freshly
  initialised level (`newton_res_tol` in `result.toml`); its stop guard then
  reads `early_stop_eligible`. Otherwise the guard reads `loads_not_settled` or,
  with settled loads, `residual_above_limit`, and the point is
  **not_converged**; its fields and coefficients remain a saved diagnostic
  state. The two turbulence residuals are recorded and do not enter the status.
- Files: one block writes the files of the single-block compressible points;
  two blocks write the files of the C+H points (`fields_blocks*.msgpack`,
  `field_C_full`, `field_H_full`, `wall_force_faces.csv`).
- `LUDWIG_NEWTON_THREADS` sets the worker's threads (default: one per physical core).

## Source layout

| Directory | Contents |
| --- | --- |
| `src/api/` | Job progress, study helpers and the NURBS designer's routes. |
| `src/backends/` | CFD, JXfoil, and XFOIL adapters and orchestration. |
| `src/diagnostics/` | Convergence, residual, and time-history analysis. |
| `src/geometry/` | The NURBS section curve: evaluation, fits, trailing edge, and the STEP and IGES writers. |
| `src/lbm/` | LBM case construction, fields, and backend. |
| `src/lowspeed/` | Pressure-solver backend configuration and result handling. |
| `manifests/` | Checksums for pinned LBM and pressure-solver snapshots. |
| `src/mesh/` | Mesh generation, transforms, audits, and streamline alignment. |
| `src/references/` | Optional experimental reference integration. |
| `src/runtime/` | Shared source receipts and compressible worker components. |
| `src/workers/` | Isolated CFD, pressure, LBM, and underwater worker entry points. |
| `static/` | Browser page and icon, with styles in `styles/`, scripts in `scripts/`, and Babylon.js in `vendor/`. |

The app root contains the launch scripts, static assets, manifests, and this
README. `src/server.jl` is the HTTP entry point; `src/` also holds the shared
wire, field, and GPU-lock modules. Retired Gurney insertion prototypes are
kept in the private development archive.

The app offers six backend choices: JXfoil, optional external XFOIL,
compressible C-mesh, cavitation/Species, pressure-based low-speed CFD, and
LUDWIG LBM. `solvers/` at the repository root contains only the two pinned
copies used by the LBM and pressure backends. The primary C-mesh and LBM
source is in `src/`; the compressible and Species cavitation entry modules are in
`src/compressible/` and `src/cavitation/`. JXfoil is in `third_party/JXfoil/`. The `solvers/`
directory is a snapshot store, not a catalog of all solver families.

### Native low-speed host compilation

The bundled low-speed environment is also the `PBCavNativeCache` Julia package.
Its host-only precompile workload (CPU runs and Create mesh) exercises projection, a nonzero coupled SST
implicit step, and wall/turbulence diagnostics. Normal setup precompilation
prepares this code; the first worker can compile it when its cache is absent.
The workload imports no CUDA module and creates no device/context/graph. The
worker stores new compiled code under the private development folder's
`TEMP_DELETEABLE/airfoil_native_host_cache` depot, retaining installed dependency
depots for reads; clearing that disposable cache only causes recompilation.

A GPU run loads a second variant of the same package, with the same sources.
`gpu_code/Project.toml`, added to the load path of that process only, selects it
and switches on the GPU compiler's cache on disk. While Julia compiles this
variant it runs two tiny cases on the GPU, under the GPU lock, so that later
runs start without compiling the solver. Kernels the tiny cases do not reach
are compiled by the run that needs them. The run that prepares it takes the GPU
lock before it builds its mesh, and keeps it. If the variant cannot be compiled,
the log says `PB GPU CODE: not prepared`, the run uses the plain package, and
the next attempt follows after an hour or a change of the solver.

Each job still starts a fresh owned process, which takes the existing GPU lock
before it uses the GPU. Before use, the package checks its loaded native
and generator sources plus locked environment against their recorded bundle.
The app's approved snapshot manifest remains the admission check. Older pinned
snapshots without the package retain their direct-include worker path. A broken
or changed named package is refused rather than silently treated as legacy.

Run `julia tools/tests/lowspeed_native_cache.jl` for CPU component checks of all
state arrays and diagnostics against direct/legacy loading, source invalidation,
both actual worker loading prefixes and absence of CUDA loading. The small
host workload is not an airfoil convergence or full GPU performance benchmark.

## Solver evidence

Open **Design → Solver evidence** or use `/airfoil-lab#evidence` to inspect installed comparisons. The optional local measurements live beside the design catalog in `engineering/evidence.json` with a companion `evidence.sha256`. Missing or unreadable local evidence leaves design tools available. Each comparison applies only to its stated section, solver, flow and measured quantity.

For new points **Results → Operating limits** separates the native numerical result from agreement with available measurements. The point CSV records the decision, reasons and comparison differences. A review means check the reason before use. Screening means the numerical checks passed without a matching physical comparison. A comparison is local to the stated reference. Use repeat calculations at the required lift, grid and time resolution to decide whether small design differences matter.

- Low-speed and panel forces use the 80-grit measured curve for the supported NACA 0012 case. Mach number, geometry, roughness and transition assumptions can differ. Pressure uses measured tap locations only. A peak between taps can be missed.
- Steady transonic comparisons report upper-surface sonic recompression only when resolved. Review unresolved crossings, local pressure errors and changes with mesh refinement. Settled loads alone do not ensure small equation residuals.
- Free-fluid water runs using the conservative Species solver now save vapor volume at the same times as the force record, summing physical cells across the blocks. Four equal time intervals in the averaging window are integrated with the actual step times. Review spread above 15% of mean volume. This screen stays separate from the existing force sampling qualification. A final pressure field is instantaneous.
- Tunnel water results add a separate four-chord-time summary from the full inventory when the record covers at least 12 chord times with an integer cadence of at least 10 frames per chord time. For example, select 12 chord times and 120 frames. The final four intervals use the saved end-of-frame values. Missing ledgers, time mismatches and short histories remain visible. Pressure averages use the recorded wall stations when available.
- The operating check never revises a native stop reason, replaces a missing measurement, or turns a nearby case into a validated range. Its thresholds are practical review triggers.
