# The hydrofoil section's lowest pressure: a third opinion

Registered on 25 December 2026 before any run of this study. User, 25 Dec: "3 yes" to starting on the hydrofoil section next.

## Question

At fixed lift and in incompressible flow the design of iteration 42 has these lowest pressures, against the limit −σ\*:

| Point | Re | Lift | −σ\* | Hydrofoil solver (Spalart–Allmaras), stage W | JXfoil (blend, trips at 0.01 c) |
|---|---:|---:|---:|---:|---:|
| 1 | 3.5e6 | 0.50 | −0.52 | −0.5415 at 1.037° | −0.7812 at 2.104° |
| 2 | 5.0e6 | 0.26 | −0.38 | −0.3808 at 1.090° | −0.3919 at 1.348° |
| 3 | 6.0e6 | 0.19 | −0.33 | −0.3302 at 0.517° | −0.3393 at 0.728° |
| 4 | 4.0e6 | 0.37 | −0.44 | −0.4427 at 1.149° | −0.4721 at 1.623° |
| 5 | 6.0e6 | 0.18 | −0.33 | −0.3302 at 0.720° | −0.3379 at 0.904° |
| 6 | 8.0e6 | 0.13 | −0.32 | −0.3073 at 0.817° | −0.3126 at 0.935° |

The two differ most at point 1, because JXfoil needs 1.07° more incidence for the same lift and the nose then carries a
suction peak. No margin can be stated until this is explained. Airfoil Lab's low-speed solver (k-omega SST, its own
code, mesh and far field) now does a point in about a minute, so it can be the third reading.

## Runs

- Sections: the six exact outlines with their blended flaps (`sections.jl`), turned and scaled to a unit chord. Incidence and
  lift are converted back to the design's frame and nominal chord.
- Standard mesh, steady mode, no turbulence ahead of 0.01 c on both sides (JXfoil's trips), free air.
- Each point at the hydrofoil solver's incidence and at JXfoil's, then at the incidence that gives the target lift.
- Point 1 again on the Fine mesh and turbulent from the nose.

## Expected

- E1. At the hydrofoil solver's incidence the lift is below the target at every point (SST gave 5.8 % less than SA on the
  12 % section of this family): 2 to 10 % below at point 1.
- E2. The incidence at the target lift lies between the two others at every point.
- E3. Point 1's lowest pressure at the target lift lies between −0.56 and −0.70.

## How it will be read

The matched lift must be within 0.002 of the target; the lowest wall pressure is then corrected to the target with the slope
of the two nearest runs. Runs that do not settle are not read.

- Third reading within 0.03 of the hydrofoil solver at point 1: that solver's pressures stand, and the margin still to be won
  is its own.
- Within 0.06 of JXfoil: the design is redone against limits tightened by the difference.
- Between: the spread of the three is a model uncertainty. The next design holds the limit in the lowest of the two
  field solvers, with JXfoil as a check.

This compares computations. It says nothing on when vapour really forms.
