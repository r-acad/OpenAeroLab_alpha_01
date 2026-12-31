# README of Airfoil Lab: predicted transition, thick edges, the factor (24 Dec 2026).   edit_c24_readme.jl <repo>
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
rep(joinpath(ARGS[1],"apps","airfoil_web","README.md"),
"A steady solution need not exist near stall or behind a thick edge. The run\nthen ends without a steady stop and says so.\n" => """A steady solution need not exist near stall or behind a thick edge. The run
then ends without a steady stop and says so.

The C+H mesh takes trailing edges up to about 3 % of the chord. Above 0.6 % the
wake gets 72 cells instead of 64 (before the subdivision), so that neighbouring
cells still differ by less than the mesh check's 20 %.

**Boundary layer** in the Advanced flow group (request key
`lowspeed_transition`):

- **Turbulent from the nose** (`turbulent`, the default): the turbulence model
  acts on the whole section.
- **Laminar up to predicted transition** (`predicted`): on each side the layer
  is laminar up to the point where JXfoil predicts transition or laminar
  separation, whichever is first, at the same angle, Reynolds number and Ncrit
  (`ncrit`, 9 by default), and at most up to 0.9 of the chord. The points are
  in the result's notes and diagnostics. JXfoil cannot model a Gurney flap, so
  the option is refused with one, and an angle at which JXfoil finds no
  solution ends with an error.

The measured drag usually lies between the two. On NACA 0012 in a wind tunnel
without roughness strips (Ladson, NASA TM 4074; 0, 10 and 15 degrees, Re 2 to 9
million) the mean drag error is 21 % turbulent from the nose and 14 % with the
laminar part, and ten of the twelve measurements lie between the results. Near
stall the first gives too much drag, as the reference codes with the same
turbulence model do, and the second somewhat too much lift.
""",
"Advanced API keys: `lowspeed_cpl_au` (preconditioner factor) and\n`lowspeed_cpl_restart` (1 to 120) apply to both methods." => "Advanced API keys: `lowspeed_cpl_au` (preconditioner factor; the steady mode\notherwise takes it from the number of cells) and `lowspeed_cpl_restart` (1 to\n120) apply to both methods. The loads do not depend on them.")
