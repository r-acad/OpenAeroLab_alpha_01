# JXfoil: features that only XFOIL had (started 7 Dec 2026)

User, 7 Dec 2026: "When you can implement in JXFoil the missing features that only exist in XFoil now". Work is done in a
worktree of the public repository (`TEMP_DELETEABLE/worktrees/jxfoil-xfoil-parity`, branch `jxfoil-xfoil-parity`, from main
c139e05), because queued jobs load the public working tree. The worktree is disposable; this folder keeps the patch and the evidence.
Nothing is committed or pushed until the user asks.

## Stage 1: forced transition (XFOIL's XTR). Done 7 Dec 2026, 18:46 Madrid

Patch: `jxfoil_forced_transition_20261207.patch` (`git apply` on main c139e05; 7 files, +169 -11).

What it adds
- Keywords `xtr_top`, `xtr_bot` (x/c of a strip on each surface; 1 = none) on `solve_coupled_case_viscal`,
  `solve_coupled_case_viscal_trace`, `solve_coupled_polar_viscal` and `viscal_derivatives`; `with_forced_transition(flow, xu, xl)`.
- The strips travel in `BLFlowParams` (`xstrip_top`, `xstrip_bot`). When the BL state is built, each strip becomes an arc length
  from that side's trailing-edge node (`_viscal_trip_arcs`: XFOIL's XIFSET geometry, chord-projected coordinate inverted by Newton).
  `_viscal_xiforc` turns it into XFOIL's XIFORC at the four places that used to pin XIFORC to the trailing edge. TRCHEK2 itself was
  already a literal port and needed no change.

Checks (all in this folder)
- `battery.jl` + `cases.txt` -> `battery_jx.txt` against `battery_xf.txt` (the executable through
  `cav_newton_20261122/xfoil_forced.sh`): 36 points, three sections, Re 5e5 to 6e6. Largest gaps 0.0002 in C_L, 0.00001 in C_D.
  12 more points are in the package tests (`runtests_20261207.txt`: 96 checks pass).
- `bitwise.jl`: free-transition results of the patched tree against the public tree, printed to the last bit: identical on 20 lines
  (`bitwise_public_tree.txt`, `bitwise_patched.txt`).
- Derivatives with strips at 0.1 c (NACA 0012, 4 deg, Re 3e6): dC_L/dalpha dual 0.113700 against a fine scan 0.113700;
  camber mode 0.111621 against 0.111620.
- Picture: `forced_transition_parity_20261207.png` (`polar_data.jl`, `forced_transition_plot.jl`; sent to Telegram).

Three things found on the way
1. A strip between the stagnation point and the first BL station. XFOIL's TRCHEK2 asks XIFORC > X1 from the second interval on, so
   it never forces there, and its interpolation weight goes negative. On the NACA 0012 at Re 6e6 with strips at 0.005 c the
   executable leaves the lower surface laminar at 4.0 and 4.25 deg (C_D 0.00668 after 0.00866 at 3.75 deg) and returns NaN at
   4.5 deg. JXfoil forces in the first interval: 0.00873, 0.00880, 0.00888. This is a deliberate difference from XFOIL.
2. Stagnation point past the strip: free transition on that side, as XFOIL (from 4.75 deg in the same case, both codes
   C_D 0.00701). So "fully turbulent" with strips at the very nose is not fully turbulent at incidence: use about 0.05 c.
3. The solver's continuation cross-check (`_viscal_alpha_continuation_rescue`) seeds its steps with the older surface march, which
   knows no strips. With strips it diverged on a 2-degree jump and its wreck was preferred over the correct direct solve
   (C_D 0.00098 for 0.00366). A tripped side now takes the step's own MRCHUE march as seed. The direct seeded start still uses the
   older march; it gave the right answer in every case run.

## Stage 2: Mach number (XFOIL's MACH, the Karman-Tsien correction). Done 7 Dec 2026, 20:48 Madrid

Patch: `jxfoil_parity_stage1_2_20261207.patch` (`git apply` on main c139e05: stages 1 and 2 together; the stage-1 patch alone stays
beside it). Patch scripts of this stage, in order: `TEMP_DELETEABLE/jxfoil_parity/patch2.jl ... patch2f.jl` (disposable).

What it adds
- Keyword `mach` (0 <= mach < 1; 0 = incompressible, the default) on `solve_inviscid_case`, `solve_coupled_case_viscal`,
  `solve_coupled_case_viscal_trace`, `solve_coupled_polar_viscal` and `viscal_derivatives`; exported `sonic_cp(mach)` (XFOIL's CPSTAR).
- Inviscid: Cp and the force integration carry the Karman-Tsien factor (XFOIL's CPCALC, CLCALC).
- Viscous: `BLFlowParams` gains `tkbl`, `tkbl_ms`, `minf` (XFOIL's COMSET); the BL system transforms the edge speed (BLPRV), the
  Newton update's lift uses the corrected Cp (UPDATE), the drag the corrected wake speed (CDCALC). The literal `xbl_*` system already
  carried every compressibility term; the work was to stop passing zeros at the call sites.
- `XFOIL_HVRAT = 0`: see the first finding below.

Checks (all in this folder)
- Mach 0 unchanged: `bitwise.jl` again, `bitwise_stage2.txt` identical to `bitwise_public_tree.txt` (20 lines, last bit).
- Inviscid: `inviscid_mach.jl` -> `inviscid_mach_jx.txt` against `inviscid_mach_xf.txt` (XFOIL polar files): 27 points (three sections,
  Mach 0.3/0.5/0.7, 0/2/4 deg), every printed digit of C_L and C_m equal; surface Cp at 4 deg within 5e-6 of XFOIL's CPWR files
  (their rounding).
- Viscous: `battery_mach.jl` + `cases_mach.txt` -> `battery_mach_jx.txt` against `battery_mach_xf.txt` (`xfoil_case.sh`), compared by
  `compare_mach.jl` -> `compare_mach.txt`: 44 points; XFOIL itself not converged on 5 (left out); 38 compared with largest gaps
  0.0002 in C_L, below 0.00005 in C_m and 0.000005 in C_D, 0.0003 in upper x_tr (lower x_tr 0.003: transition in the last interval
  before the trailing edge, where JXfoil prints 1.0000 and XFOIL 0.997-0.998); 1 point on another solution (third finding).
- Derivatives (scratch `d2.jl`, `d3.jl` in TEMP_DELETEABLE/jxfoil_parity; the same checks are in the package tests): inviscid duals
  against central differences to 1e-5 (Float64 path); viscous with strips at 0.1 c, Mach 0.5, 4 deg: dC_L/dalpha -0.21 %, camber mode
  +0.52 % against fine scans; Mach 0.7, 2 deg: -0.02 %, +0.45 %. Free transition, Mach 0.5: 0.1301 at 3.95 deg and 0.1317 at 4.05 deg
  against scan steps of 0.129-0.133; at 4.00 deg exactly 0.0884 with `cl_mismatch` 1.3e-4 (fourth finding).
- Package tests: 164 checks pass (`runtests_stage2_20261207.txt`; 96 after stage 1), among them 13 viscous and 4 inviscid points against the executable on the tests' own section, Mach 0 by the keyword bit for bit, and the derivative checks. `sonic_cp` was added after the bit-identity run; it touches no computation.
- Picture: `mach_parity_20261207.png` (`polar_mach_data.jl`, `mach_plot.jl`; sent to Telegram). Its polars (NACA 0012, Re 3e6,
  Mach 0, 0.3, 0.5, 0.7, 0 to 5 deg in half degrees; `polar_mach_jx.txt`, `polar_mach_xf.txt`): 41 points within 0.0003 in C_L and
  0.000005 in C_D; XFOIL not converged on 3 (Mach 0.3 at 2.5 and 3 deg, Mach 0.7 at 0 deg), where JXfoil converges.

Findings
1. The XFOIL executable solves with HVRAT = 0. xbl.f and xblsys.f read HVRAT from the common block but only the plot routines
   (blplot.f, dplot.f) assign 0.35, so the viscosity varies as sqrt(T) in the solver. JXfoil's model default is 0.35; with it
   transition was shifted against the executable by 0.0003 c at Mach 0.3 and 0.002 c at Mach 0.7. The `mach` keyword uses 0; the
   flow record (`_xfoil_bl_flow_params(re; minf, hvrat)`) carries any other value. At Mach 0 the constant has no effect.
2. Strongly supercritical cold starts. XFOIL's BLKIN has no floor on Hk and DAMPL returns NaN for Hk <= 1 ("TRCHEK2: N2 convergence
   failed"); beyond the limiting speed of the gas BLKIN returns NaN; XFOIL then recovers through its "garbage: extrapolate" branch or
   fails. Julia throws instead, so JXfoil takes the amplification rate at Hk = 1.05 and holds the transformed edge speed just below
   the limit (0.5 u^2 HSTINV = 0.99); a final state at the limit is returned not converged, status `:edge_speed_limit`. NACA 0012,
   Re 3e6, Mach 0.7: polar to 5.5 deg equals XFOIL; JXfoil's cold start at 5.5 deg does not converge (XFOIL's does); 6 deg: neither.
3. One battery point on another solution: c9, Re 3e6, Mach 0.5, stepped 0 -> 2 deg: C_L 0.5197, C_D 0.00394 against XFOIL's 0.5251,
   0.00401 (XFOIL from eight different approaches, JXfoil cold, and JXfoil stepped 0, 1, 1.5, 2 all give 0.5251). The two states
   differ by the interval that holds lower-surface transition (x/c 0.9653 against 0.9671, one station apart) on a laminar-separated
   trailing edge (Hk 3.3-3.6). The seeded solve converges on the first even at tolerance 1e-6; the solver's own verification restart
   finds the second (its note: verify_dcl 0.0054) and `_plateau_verification_consistent` still accepts the first. Nothing in this is
   particular to the Mach number (my reading; not reproduced at Mach 0), and the default path must stay bitwise, so it is left as
   found and written into the package README. Open item: tighten that acceptance rule as an opt-in.
4. Points where XFOIL itself cycles. On the test section (naca4_airfoil(12) = sections/n12jx.dat) at Mach 0.5, Re 3e6, 4.00 deg, free
   transition, the executable does not converge in 400 iterations (transition at a station edge). JXfoil returns a converged value
   equal to XFOIL's last iterate (0.5247), but the dual restart does not settle there: `cl_mismatch` 1.3e-4 (1e-7 elsewhere) and a
   derivative of 0.088 between neighbours of 0.130 and 0.132. The point is left out of the tests; the mismatch is the flag to read.
5. Two NACA 0012 files are in use: the tests' `naca4_airfoil(12)` (written as `sections/n12jx.dat`) and the batteries'
   `sections/n12.dat`; their lift differs by 6 % at the same condition. XFOIL references must be taken on the right one
   (`tests_mach_xf.txt` holds those of the package tests).

## Stage 3: fixed lift and the Reynolds/Mach types (XFOIL's CL, CSEQ and TYPE). Done 7 Dec 2026, 22:20 Madrid

Patch: `jxfoil_parity_stage1_4_20261207.patch` (`git apply` on main c139e05: stages 1 to 4 together; the earlier patches stay beside it). Patch
scripts of this stage, in order (copies here): `patch3.jl` (writes `operating_modes.jl`), `fix3b.jl`, `fix3c.jl`.

What it adds
- New file `src/operating_modes.jl`: `xfoil_type_conditions(type, reynolds, mach, cl)` (XFOIL's MRCL), `solve_inviscid_case_cl`,
  `solve_coupled_case_viscal_cl`, `solve_coupled_polar_viscal_cl` (the incidence is the unknown), and the keyword `type` (1, 2, 3) on
  `solve_inviscid_case`, `solve_coupled_case_viscal`, `solve_coupled_polar_viscal`.
- Design: XFOIL carries the lift or the incidence as one more Newton unknown; here a secant iteration runs around the unchanged
  solves, each started from the one before (three to five solves per point). `cl_tol` 5e-5: two solves at one point repeat to
  about 2e-5 in C_L, so 1e-5 could not be met (first attempt).
- Per-side Ncrit was on my list and is dropped: this XFOIL (6.97) has a single ACRIT.

Checks (all in this folder)
- `xfoil_oper.sh` (XFOIL wrapper: section, Re, Mach, strips, type, seq|cold, A|C, values; Re = 0 inviscid through a polar file),
  `cases_oper.txt` (15 lines, 40 points, three sections), `battery_oper.jl` -> `battery_oper_jx.txt` against `battery_oper_xf.txt`.
  XFOIL not converged on 2 points (left out). Inviscid, 11 points: every printed digit. Types 2 and 3 at a given incidence, 6
  points: C_L within 0.0001, C_D to the printed digits. Fixed lift, viscous, 21 points: incidence within 0.001 deg on 15 (C_D and
  transition to the printed digits); 0.002 to 0.008 deg on 6.
- The six: `oper_gap_check.jl` / `.txt`: both codes at given incidences agree there (c9, Re 1e6: C_L 0.7000 at 3.470 deg and
  0.6998 at 3.472 in both: the lift falls as transition jumps forward, so C_L 0.7 has two incidences; n66 type 3: XFOIL's own
  fixed-lift answer 7.990 deg gives 0.8006 when XFOIL is run at 7.990). Two of the six are flagged `:cl_not_reached` by JXfoil
  (n66, type 2, M 0.73 and 0.57: 0.0005 and 0.0003 short): `scan_n66_oper.jl` / `.txt`: JXfoil's lift against incidence is rough
  there at the 0.002 level, with two non-converged points in a 0.12 deg scan.
- Default path unchanged: `bitwise.jl` again, `bitwise_stage4.txt` against `bitwise_public_tree.txt`: identical (20 lines, last bit).
- Package tests: 237 pass (`runtests_stage4_20261207.txt`): the 164 of stages 1 and 2, 46 for fixed lift and the types, 19 + 8 for the hinge moment and its derivatives.
- Picture: `oper_hinge_parity_20261207.png` (`oper_hinge_plot.jl`; sent to Telegram), panel (a).

Findings
1. Where the lift is flat or double-valued in incidence (transition moving forward quickly), a lift coefficient does not fix the
   incidence to better than a few thousandths of a degree, in either code; the comparison to make there is at equal incidence.
2. The roughness of JXfoil's lift curve on the laminar section at high Mach number (far above the validity of the Karman-Tsien
   correction) is the viscous solve's, not the fixed-lift search's: neighbouring incidences 0.01 deg apart differ by up to 0.002 in
   C_L and by 0.03 c in upper transition. XFOIL's fixed-lift Newton converges at those two points. Left as found (the default
   path must stay bitwise); same family as stage 2's finding 3.
3. Two corrections after the first tests: the inviscid search could not meet 1e-7 at C_L 3 (single-precision panel solution
   resolves a lift of 3 to 2.4e-7): it now stops at the best incidence once its steps no longer move the lift; and a viscous
   search whose first solve fails (lift far above the maximum: the inviscid first guess is deep in the stall) now halves the
   incidence until a solve converges (C_L 3 asked on NACA 0012, Re 3e6: returns 1.654 at 18.84 deg, flagged).

## Stage 4: flap hinge moment (XFOIL's FMOM and FNEW). Done 7 Dec 2026, 22:20 Madrid

Patch script: `patch4.jl` (writes `hinge_moment.jl`, exports).

What it adds
- New file `src/hinge_moment.jl`: `hinge_moment(result, xhinge; y, yt = 0.5, rule = :xfoil, mach)` for inviscid and viscous
  results, returning moment, forces, hinge point and the two surface points on the hinge line; `flap_hinge(af, xhinge; arc,
  yhinge)`, the hinge that `deflect_flap` uses. Generic in the number type (inviscid results on duals give derivatives).
- `rule = :xfoil` is MHINGE line by line; `rule = :surface` the integral over the flap's outer surface.

Checks
- `xfoil_hinge.sh` (section, Re, Mach, strips, incidence, hinge x, hinge y or T<y/t>), `cases_hinge.txt` (14 cases: n12jx, n66,
  c9, and n12jx with a flap at 0.75 c deflected +10 and -10 deg, written by `battery_hinge.jl ... make`), `battery_hinge.jl` ->
  `battery_hinge_jx.txt` against `battery_hinge_xf.txt`: moment and both forces equal XFOIL's six printed decimals on 11 cases;
  on 3 they differ by 1e-6 (two cases) and by 2e-6 in the moment, 2e-5 in the y force (n66, free transition, 2 deg).
- Package tests: with the stage-3 ones, above. The in-memory test section gives a panel solution 2e-6 (moment) to 2e-5 (forces)
  from the loaded file's, so the test tolerances are those; on the loaded file the agreement is to the digit (the battery).
- Picture: the same file, panel (b).

Findings
1. XFOIL's FMOM is not the integral over the flap. MHINGE's loop keeps every panel with S(I-1) < TOPS or S(I) > BOTS, which
   includes the two panels that hold the hinge line, whole; it then adds "the chunk missed in the loop" from the last flap node to
   the hinge line, which the loop did not miss; and it loads the two cuts from the surface to the hinge point with the pressure of
   that chunk. On the 14 cases XFOIL's moment exceeds the surface integral by 1 to 17 % where the moment is of ordinary size
   (absolute difference -5.5e-4 to +8.5e-4 q c^2), and the x force is mostly the cuts' (for example -0.0103 against -0.0030).
   JXfoil reproduces it under `rule = :xfoil` (the default, for parity) and offers `rule = :surface`.
2. A viscous result does not carry its Mach number; `hinge_moment` asks for it and refuses a value that does not reproduce the
   result's own inviscid pressures.
3. Sign: XFOIL's moment is positive anticlockwise (air raising the trailing edge), the opposite of C_m's sign and of the usual
   hinge-moment convention; kept, and stated in the docstring and README.

## Stage 5: geometry tools (XFOIL's GDES commands and INTE). Done 7 Dec 2026, 23:21 Madrid

Patch: `jxfoil_parity_stage1_5_20261207.patch` (`git apply` on main c139e05: stages 1 to 5 together, the three new source files
included; `git apply --check -R` passes on the worktree; the earlier patches stay beside it). Sources of this stage, copies here:
`geometry_tools.jl` (the new file), `patch5.jl` (installs it, adds the include and the exports), `tests_gdes.jl` +
`append_tests5.jl` (the package tests), `readme_stage5.md` + `readme5.jl` + `readme5b.jl` (the package README section).

What it adds
- New file `src/geometry_tools.jl` (609 lines), all exported, generic in the number type (dual numbers pass through):
  `thickness_camber` and `geometry_parameters` (GETCAM, GETMAX, GEOPAR), `scale_thickness_camber` (TFAC),
  `set_thickness_camber` (TSET), `set_highpoints` (HIGH), `scale_le_radius` and `le_radius` (LERA), `set_te_gap` (TGAP),
  `normalize_airfoil` (UNIT), `rotate_airfoil`, `derotate_airfoil`, `chord_angle` (ADEG, DERO), `translate_airfoil`,
  `scale_airfoil` (TRAN, SCAL, mirror included), `corner_angles` (CANG), `bending_properties` (BEND),
  `interpolate_airfoils` (INTE).
- Each function returns a new section with the same points (no repanelling), as XFOIL's buffer airfoil after the command.
- Keyword `tol` on the functions that search each point's opposite point (XFOIL's SOPPS): default 1e-12; `tol = 1e-5` is
  XFOIL's own stopping rule and reproduces its files.

Checks (all in this folder)
- `xfoil_gdes.sh` (XFOIL wrapper: section, output, GDES commands; or INTE with two files and a fraction), `cases_gdes.txt`
  (34 cases) + three INTE cases, `run_gdes_xf.sh` -> `battery_gdes_xf.txt` and `gdes/x_<tag>.dat` (XFOIL's saved sections);
  `battery_gdes.jl [tol]` -> `gdes/j_<tag>.dat` and the comparison.
  At XFOIL's tolerance (`battery_gdes_jx.txt`, sections kept in `gdes_xfoil_tol/`): 37 cases, 407 of 425 printed numbers equal
  to XFOIL's digits; largest coordinate gap 6.0e-7 in x, 2.5e-6 in y.
  At the default tolerance (`battery_gdes_jx_tol1e-12.txt`): 383 of 425; gaps 9.6e-6 and 4.0e-5 (finding 1).
- What is left at XFOIL's tolerance is its single precision: `gdes_check_g2.jl` -> `gdes_single_precision.txt`: the same
  functions on Float32 points land within 7e-9 to 8e-8 in y of XFOIL's files on four cases (Float64: 1e-7 to 2e-6); x is
  limited by the seven digits XFOIL prints.
- Derivatives: `gdes_check_g3.jl` -> `gdes_derivatives.txt`: dual-number derivatives against central differences agree to
  1e-10 or better, the leading-edge radius to 4e-8.
- Default path unchanged: `bitwise.jl` again, `bitwise_stage5.txt` against `bitwise_public_tree.txt`: identical, 20 lines.
- Package tests: `runtests_stage5_20261207.txt`: 287 checks pass (237 before, 50 new on NACA 4412; XFOIL's references for
  them in `tests_gdes_xf.txt`, the section in `sections/n4412jx.dat` by `make_n4412.jl`).
- Picture: `geometry_tools_parity_20261207.png` (`gdes_plot.jl`; sent to Telegram): (a) a chain of four commands (TSET, HIGH, LERA, TGAP; the Telegram caption says five, wrongly) on the N66
  section against XFOIL's points; (b) finding 1.

Findings
1. XFOIL's opposite-point search stops at 1e-5 of the arc length. On a changed section that leaves the 10 to 20 points
   nearest the leading edge displaced by up to 2e-5 chord (TSET, TFAC) or 4e-5 (HIGH), unevenly from one point to the next
   (largest jump between neighbours 1.6e-5 to 2.8e-5 chord; `gdes_tol_gap.jl`, `gdes_tol_shape.jl` -> `gdes_tol_shape.txt`).
   JXfoil converges the search by default and offers XFOIL's rule as `tol = 1e-5`; with it the two codes' displacements agree
   to 1e-7 chord (panel b of the picture).
2. TSET does not set what it reports. It takes its scale factors from the thickness and camber measured along y at equal x
   (GETMAX) and applies them normal to the chord line (THKCAM). A requested camber of 0.03 gives 0.029757 on NACA 4412 and
   0.0303 on the N66 section; the thickness is met to about 1e-5. Kept as XFOIL's; stated in the docstring and README.
3. TGAP on a sharp trailing edge opens less than asked: its direction vector is not of unit length there (length = cosine
   of half the edge angle), so a 24-degree edge opens to 0.978 of the gap. Kept as XFOIL's.
4. A closed edge left by an earlier command with a residue of 4e-19 took the gap direction from rounding noise (found by a
   package test). JXfoil treats a gap below 1e-12 chord as sharp (XFOIL: any gap above zero is blunt).
5. `set_thickness_camber` refuses a camber on an uncambered section (the implied factor is unbounded; XFOIL asks at the
   prompt), and `set_highpoints` is meant for sections whose chord lies along x, as XFOIL's HIGH.

## Stage 5b: NACA 5-digit sections and repanelling (XFOIL's NACA, PANE and PPAR). Done 7 Dec 2026, 23:49 Madrid

Patch: `jxfoil_parity_stage1_5b_20261207.patch` (`git apply` on main c139e05: stages 1 to 5b together, four new source files;
`git apply --check -R` passes on the worktree). Sources of this stage, copies here: `panel_tools.jl` (the new file),
`patch5b.jl` (installs it, the include, the exports), `tests_pane.jl` + `append_tests5b.jl`, `readme_stage5b.md` +
`readme5b_pane.jl` (a subsection of the package README's "Geometry tools").

What it adds
- New file `src/panel_tools.jl`: `xfoil_naca5_airfoil(code; npan = 160)` (naca.f NACA5 in single precision as XFOIL computes it,
  then the panelling) and `repanel_airfoil(af; npan, cvpar, cterat, ctrrat, xsref1, xsref2, xpref1, xpref2, name)`, the public
  door to the panelling routine `_xfoil_pangen` that the package already had for `xfoil_naca4_airfoil` (PPAR's N, P, T, R, XT,
  XB). No existing function is changed.

Checks (all in this folder)
- `xfoil_pane.sh` (XFOIL wrapper: `NACA <designation> <output>` or `PANE <section> <output> ["<PPAR command>" ...]`),
  `cases_pane.txt` (21 cases: eight 5-digit sections, four loaded sections with the default panelling, six with changed
  settings, three 4-digit sections by the generator that was already here, as a control), XFOIL's files `pane/x_<tag>.dat`
  (`battery_pane_xf.txt`), `battery_pane.jl` -> `pane/j_<tag>.dat` and `battery_pane_jx.txt`: every case has XFOIL's number
  of points; the points lie on XFOIL's outline to 1.2e-8 to 1.3e-7 chord (normal distance) and sit along it within 8.7e-7 to
  1.3e-5 chord of XFOIL's; 403 of 6760 coordinates equal XFOIL's seven printed digits. The three control sections show the
  same (along 8.9e-7 to 3.0e-6, normal 2e-8): the new functions are at the parity level of the existing panelling.
- Default path unchanged: `bitwise_stage5b.txt` against `bitwise_public_tree.txt`: identical (20 lines).
- Package tests: `runtests_stage5b_20261207.txt`: 305 of 305 pass (287 before, 18 new), no failure, no error.
- Picture: `naca5_repanel_parity_20261207.png` (`pane_plot.jl`; sent to Telegram).

Findings
1. The panelling does not reproduce XFOIL's node positions to its printed digits, in the new functions or in the generator the
   package already had (whose docstring says "identical panel coordinates"): the nodes are on the same outline to single
   precision but slide along it by 1e-6 to 1e-5 chord (a six-hundredth of a panel at most). XFOIL's panelling iteration stops
   at a change of 1e-3 and runs in single precision; JXfoil's runs in Float64. Not changed; the docstring of the old function
   is left as it was (it is outside this stage) and the README states the measured level.
2. XFOIL's NACA5 adds the thickness along y, not normal to the camber line, and knows only the camber lines 210 to 250 (no
   reflexed 2x1 series); `xfoil_naca5_airfoil` follows it and refuses other designations.
3. XFOIL's PPAR menu repanels at the first blank line and leaves at the second (the wrapper's first version sent one and
   lost the SAVE).

## Stage 5c: point commands (XFOIL's CADD, HALF, LINS, SCHECK; ADDP, MOVP, DELP by index). Done 8 Dec 2026, 00:02 Madrid

Patch: `jxfoil_parity_stage1_5c_20261207.patch` (`git apply` on main c139e05: stages 1 to 5c together, five new source files;
`git apply --check -R` passes on the worktree). Sources of this stage, copies here: `point_tools.jl` (the new file),
`patch5c.jl` (installs it, the include, the exports), `tests_point.jl` + `append_tests5c.jl`, `readme_stage5c.md` +
`readme5c.jl` (a subsection "Point commands" of the package README).

What it adds
- New file `src/point_tools.jl`, all exported: `refine_corners(af; atol, spline, xlimits)` (GDES CADD, routine AREFINE: a point
  a third of a segment before and after every corner above the angle; XFOIL's default angle, half the largest; spline parameter
  the point count or the arc length; x limits), `halve_points` (HALF), `scale_y_linear` (GDES LINS),
  `remove_short_segments(af; stol)` (SCHECK, which XFOIL runs with 0.2 after FLAP), `add_point`, `move_point`, `delete_point`
  (ADDP, MOVP, DELP with an index in place of the cursor). No existing function is changed; duals pass through.

Checks (all in this folder)
- XFOIL wrappers: `xfoil_gdes.sh` for the GDES commands (`"CADD <angle> <1|2> <x1> <x2>"`; XFOIL's defaults with the arguments
  `"CADD" "" "" ""`; `"LINS <x/c 1> <factor 1> <x/c 2> <factor 2>"`) and the new `xfoil_point.sh HALF <section> <output>`
  (HALF, PCOP, SAVE). Coarse sections for the corner cases by `make_coarse.jl`: `sections/n4412c.dat` (41 points),
  `sections/n66c.dat` (80 points). `cases_point.txt` (19 cases: ten CADD, four LINS, five HALF), XFOIL's files
  `point/x_<tag>.dat` (`battery_point_xf.txt`), `battery_point.jl` -> `point/j_<tag>.dat` and `battery_point_jx.txt`: the
  number of points equals XFOIL's in all 19 cases; 3851 of 4420 printed coordinates equal XFOIL's seven digits; largest gap
  5.0e-7 in x (the seventh significant digit of an x above 1) and 5.0e-8 in y; the largest corner angle after each CADD
  equals the one XFOIL prints (to its three decimals but for one case, -11.687 against -11.686).
- SCHECK and the three index commands have no headless XFOIL run of their own (SCHECK runs inside FLAP, whose JXfoil
  counterpart `deflect_flap` builds the hinge region differently; the other three need the cursor): they are checked by
  construction in the package tests (a planted splinter segment; add then delete returns the section).
- Default path unchanged: `bitwise_stage5c.txt` against `bitwise_public_tree.txt`: identical (20 lines).
- Package tests: `runtests_stage5c_20261207.txt`: 344 of 344 pass (305 before, 39 new), no failure, no error.
- Picture: `point_commands_parity_20261207.png` (`point_plot.jl`; sent to Telegram).

Findings
1. XFOIL's HALF copied to the current section with PCOP fails silently above its 360-point limit for the current section
   (the 801-point NACA 0012 file halves to 401 points and nothing is saved): that case was replaced by the 161-point one.
2. Corner refinement is not a cure for true corners (flapped NACA 0012 file, CADD 4, both codes alike): the lower-surface
   hinge corner of 9.1 degrees is spread over three points (4.6 at most), but at the upper hinge, where the file has two
   kinks of 5.5 and 6.4 degrees a few thousandths of a chord apart, the spline overshoots and the added points sit on the
   overshoot: the angles there become 10.5 to 13.4 degrees with alternating signs, now the largest of the section (12.7 at
   the nose before). CADD is for smooth outlines with few points, as its source says (Eppler and Selig files).
3. XFOIL's CORN (a doubled point as a sharp corner) cannot be offered: the package drops repeated points when it reads an
   outline (`_xfoil_buffer_nodes`), so its splines have no slope breaks. Left out, stated in the package README.
4. LINS multiplies y itself, not the distance from the chord line: a section off its chord line is sheared as well.

## Stage 6: full-inverse design (XFOIL's MDES). Done 8 Dec 2026, 00:38 Madrid

Patch: `jxfoil_parity_stage1_6_20261208.patch` (`git apply` on main c139e05: stages 1 to 6 together, six new source files;
`git apply --check -R` passes on the worktree). Sources of this stage, copies here: `full_inverse.jl` (the new file),
`patch6.jl` (installs it, the include, the exports), `gen_tests6.jl` -> `tests_inverse.jl` + `append_tests6.jl` (the package
testset, with XFOIL's saved numbers of this folder written into it), `readme_stage6.md` + `readme6.jl` (a subsection
"Full-inverse design" of the package README).

What it adds
- New file `src/full_inverse.jl`, a port of XFOIL's `xmdes.f` (SCINIT, CNCALC, PIQSUM, FTP, ZCCALC, ZCNORM, ZLEFIND, QCCALC,
  MAPGEN, PERT, CNFILT, CNSYMM) with its tolerances and iteration limits, in double precision: the section is mapped to a
  circle (257 points), the logarithm of the surface speed is held as 65 complex mapping coefficients, a changed speed gives
  changed coefficients and those a new outline, the trailing-edge gap kept by a Newton correction of the first coefficient.
- Exported: the session type `FullInverse` and `full_inverse(af; alpha)` (MDES), `set_inverse_speed!(m, q; symmetric)` (MODI
  and READ), `filter_inverse_speed!` (FILT), `symmetric_inverse_speed!` (SYMM), `set_inverse_te!(m; gap, angle)` (TGAP,
  TANG), `set_inverse_alpha!(m; alpha | cl)` (AQ, CQ), `inverse_speed(m; alpha | cl)` (the speed at another point, session
  unchanged), `perturb_inverse_coefficient!(m, n, dcn)` (PERT), `inverse_airfoil!(m)` (EXEC). The session is changed in
  place, as the MDES menu changes XFOIL's state. Incompressible; plain numbers only (no derivatives through a session).
  No existing function is changed.

Checks (all in this folder)
- XFOIL wrapper `xfoil_mdes.sh <section> <alpha> <out.dat> <out.cn> ["<MDES command>" ...]` (LOAD, OPER/ALFA if the incidence
  is not 0, MDES, the commands, DUMP of the coefficients, PCOP, SAVE). `cases_mdes.txt`: 26 command sequences on four sections
  (NACA 4412 and 0012 of the package, the 9 % and the 66-series sections): round trips, two EXEC in a row, TGAP, TANG, FILT
  once and three times, SYMM, PERT, speed files (READ: the upper surface 5 % faster around a quarter of the outline, the lower
  4 % slower near the trailing edge; `battery_mdes.jl prepare` writes them, `mdes/q_<tag>.txt`), AQ, CQ and mixtures.
  `battery_mdes_xf.sh` -> `mdes/x_<tag>.dat`, `.cn`, `battery_mdes_xf.txt`; `battery_mdes.jl compare` -> `mdes/j_<tag>.dat`
  and `battery_mdes_jx.txt` (run from the installed package): 26 cases, none outside the tolerances; the 25 designed sections
  within 2.7e-6 chord of XFOIL's at all 257 points, the mapping coefficients within 8.6e-6, the lift of the specified speed
  that XFOIL prints after a filter within 2.0e-5, the incidence of a held lift within 2e-4 degrees (XFOIL prints four
  decimals), the lift at the start within XFOIL's four printed decimals.
- Does a designed section deliver its speed? `mdes_check.jl` -> `mdes_check.txt`, `mdes/check_<tag>.txt` (three designs: the
  two bump cases and the aft case): JXfoil's panel solution on the designed section's own points against the session's speed
  for that section, compared against the arc length and without the four points next to each end of the outline: root mean
  square 2.1e-3 to 2.2e-3 of the free-stream speed, largest 1.2e-2 to 1.4e-2, lift within 0.03 to 0.5 %. The same measure
  on the three starting sections: 2.2e-3 to 2.6e-3, largest 1.2e-2 to 2.3e-2, lift within 0.04 to 0.5 %. So the design adds
  nothing to what the mapping and the panel method differ by on any section.
- Default path unchanged: `bitwise_stage6.txt` against `bitwise_public_tree.txt`: identical (20 lines).
- Package tests: `runtests_stage6_20261208.txt`: 378 of 378 pass (344 before, 34 new), no failure, no error. The new set
  holds XFOIL's saved points and coefficients for seven of the 4412 sequences, the held lift, the 70 % delivery of finding 1,
  the panel check and six argument errors.
- Picture: `inverse_design_parity_20261208.png` (`mdes_plot.jl`; sent to Telegram).

Findings
1. The designed section does not have the speed that was asked. Measured at the peak of the asked change (4 to 5 % of the
   local speed): 90 to 93 % of it is left after the speed is given (the mapping coefficients of a closed outline in a free
   stream of speed 1) and 70 to 81 % in the section that EXEC makes (the trailing-edge gap is restored there), with changes
   of a few thousandths of the free-stream speed elsewhere on the outline. XFOIL's designed sections are the same ones (the
   parity above); it is the method, stated in the package README and in the docstring of `set_inverse_speed!`. The use is iterative: read the
   speed of the section that was made, ask again.
2. The mapping's speed is zero at the two trailing-edge points (a corner of finite angle); the panel method's node values
   there are not (0.75 and -0.71 on the NACA 4412 design). My first version of the delivery check compared point by point,
   those points included, and showed gaps of 1e-2 to 5e-2 that were this, not a defect of the design; the check was rewritten
   before anything was concluded from it.
3. The number of mapping passes at the start differs from XFOIL's by one on three of the four sections (10 against 11, 12
   against 13): the iteration stops at a change of 5e-7, which is XFOIL's single-precision noise. Compared "within one".
4. After `CQ` XFOIL holds the lift, not the incidence: every later command that changes the mapping (FILT, a new speed, EXEC)
   moves the incidence to keep it. The session has the same mode (`hold_cl`, set by `set_inverse_alpha!(m; cl = ...)`).
5. XFOIL's prompts: `TGAP` takes the gap as dx and dy (my first cases gave the gap as dx); `TANG` wants two numbers; the
   speed file of READ runs from the lower trailing edge (first column 1 - s of the session's s), and after READ XFOIL prints
   one more lift line (the lift of the file's speed before it is made realisable), which has no counterpart and is not compared.
6. XFOIL's PCOP limit of 360 points (stage 5c, finding 1) does not bite here: the designed sections have 257 points.

## Stage 7: mixed-inverse design (XFOIL's QDES). Done 8 Dec 2026, 02:09 Madrid

Patch: `jxfoil_parity_stage1_7_20261208.patch` (`git apply` on main c139e05: stages 1 to 7 together, seven new source files;
applied to a clean copy of c139e05 it gives the worktree file for file; `git apply --check -R` passes on the worktree).
Sources of this stage, copies here: `mixed_inverse.jl` (the new file), `patch7.jl` (installs it, the include, the exports),
`gen_tests7.jl` -> `tests_mixed.jl` + `append_tests7.jl` (the package testset, XFOIL's dumped numbers of this folder written
into it), `readme_stage7.md` + `readme7.jl` (a subsection "Mixed-inverse design" of the package README). The three scripts
run on the stage-6 tree give the worktree file for file (checked).

What it adds
- New file `src/mixed_inverse.jl`, a port of the mixed-inverse part of XFOIL's `xqdes.f` (MIXED, GAMQSP, SMOOQ, QSPCIR's
  speed conversion) and of the panel influence routine PSILIN with its geometry sensitivities, in double precision, with
  XFOIL's tolerances (node movement 5e-5, change of the free parameters 5e-4). A part of the outline between two nodes is
  moved, normal to itself, until it carries a prescribed speed; outside it the vortex strengths are the unknowns as in the
  analysis. One Newton system of N + 5 unknowns a step (N nodes, the stream function of the body, four free parameters).
- Exported: the session type `MixedInverse` and `mixed_inverse(af; alpha, mach, cpxx)` (QDES), `mixed_speed(m)`,
  `set_mixed_segment!(m, i1, i2)` (MARK), `set_mixed_speed!(m, q)` (MODI or a file), `smooth_mixed_speed!(m; slope)`
  (SMOO, SLOP), `reset_mixed_speed!(m)` (QSET), `mixed_airfoil!(m; iterations)` (EXEC), `restore_mixed_airfoil!(m)`
  (REST), and the field `m.cpxx` (CPXX). Inviscid; a Mach number through the Karman-Tsien correction as in XFOIL; plain
  numbers only. No existing function is changed.

Checks (all in this folder)
- XFOIL has no keyboard way to mark a segment or to read a speed inside QDES (both go through the cursor), so the comparison
  uses a test build: XFOIL's own objects with `xqdes.f` replaced by a copy that has three added commands in the QDES menu
  (IQSE i1 i2: mark by node numbers; QREA file: read the prescribed speed; QDUM file: write nodes, speeds and free
  parameters with nine digits). The solver routines are untouched. Recipe: `qdes/harness/make_harness.jl` and
  `build_harness.sh`; rebuilt once from the recipe, the new executable reproduces a saved dump byte for byte
  (`qdes/rebuild_check.dum`). Wrapper: `xfoil_qdes.sh`.
- `cases_qdes.txt`: 23 command sequences on four sections (NACA 4412 and 0012 of the package, the 66-series section with a
  sharp trailing edge, the same with 80 nodes): the section's own speed, smooth rises on the upper and the lower surface and
  near the nose, a step at one end, the end constraints, a segment from the trailing-edge node, smoothing with and without
  slope matching and three times, one iteration then ten, REST, QSET then a second design, Mach 0.5 and 0.6. Both codes read
  the same speed file (`battery_qdes.jl prepare` -> `qdes/q_<tag>.txt`). `battery_qdes_xf.sh` -> `qdes/x_<tag>.dum`,
  `battery_qdes_xf.txt`; `battery_qdes.jl compare` -> `qdes/j_<tag>.dum`, `battery_qdes_jx.txt`: 23 cases, none outside
  the bounds. Ordinary cases: designed nodes within 1.2e-5 chord of XFOIL's (at most 1.3 % of what a design moves them;
  typical 3e-6), the speed on the segment and the free parameters within 1.8e-4. With the end constraints, or with a segment
  that ends within two nodes of a sharp trailing edge: nodes within 9.3e-5, free parameters within 2.3e-3. The speed at the
  nodes anywhere differs by up to 1.0e-2 (trailing-edge and nose nodes), as it already does between XFOIL's analysis and a
  double-precision one. The segment that starts at the trailing-edge node of the sharp section runs away in both codes.
- Why the differences are XFOIL's precision and not a formula: three records.
  `qdes_roundoff.jl` -> `qdes_roundoff.txt`: XFOIL's own analysis solution, put into this code's equations, leaves a
  residual of rms 4.0e-7 (NACA 4412) and 1.5e-6 (66-series), where the code's own solution leaves 4e-16; the speeds of the two
  solutions differ by up to 3.7e-3 and 8.1e-3.
  `qdes_cpxx_sensitivity.jl` -> `qdes_cpxx_sensitivity.txt`: with the end constraints a change of 1e-4 in the speed at the
  node just outside the segment moves the free parameters by 3e-4 to 4e-4 and the nodes by about 1e-5; without them nothing.
  `qdes_single_precision.jl` -> `qdes_single_precision.txt`: a random error of XFOIL's measured residual size added to the
  equations of every Newton step, 20 samples a case: the answers move by as much as XFOIL differs or more in all eight
  cases tried (ordinary: free parameters 5e-5 to 5e-4, nodes 3e-6 to 3e-5; end constraints and the segment beside the sharp
  trailing edge: 6e-4 to 7e-3 and 2e-5 to 3e-4). The wider bounds of those two classes rest on this.
- Default path unchanged: `bitwise_stage7.txt` against `bitwise_public_tree.txt`: identical (20 lines).
- Package tests: `runtests_stage7_20261208.txt`: 422 of 422 pass (378 before, 44 new), no failure, no error. The new set
  holds XFOIL's dumped nodes and free parameters for eight designs (upper, lower, step, end constraints, from the trailing
  edge, Mach 0.5, one-then-ten iterations, NACA 0012), XFOIL's smoothed speeds with and without slope matching, the delivered
  speed written as prescribed plus free parameters, the panel solution of a designed section, REST, QSET, seven refusals and
  the runaway case with the section put back.
- Picture: `mixed_inverse_parity_20261208.png` (`qdes_plot.jl`; sent to Telegram).

Findings
1. The section does not get the prescribed speed. The free parameters shift it so that the new part joins the kept part: for
   a 3 % smooth rise on the upper surface of the NACA 4412 (0.037 at its peak) they are -0.014 and -0.012, so 0.024 is
   delivered at the peak, the two ends lose 0.014 and 0.012, and the speed on the kept part changes by up to 0.008. XFOIL's
   numbers are the same (the parity above). Stated in the package README and in the docstrings.
2. XFOIL's slope matching (SLOP) is on by default (`LQSLOP = .TRUE.` in xfoil.f). My first battery assumed off and the
   smoothed speeds differed by 3.4e-5 at the two nodes next to the segment's ends; with the default right, smoothing agrees
   to 1.6e-7. The smoothing is weak: its length is 0.002 of the outline, and a node-to-node ripple of 1 % keeps 85 % of
   its size after one pass.
3. A segment that starts at the trailing-edge node of a section with a closed trailing edge has no solution in XFOIL: its
   iteration asks for node movements of thousands of chords. The port runs away the same way; `mixed_airfoil!` stops when a
   node is asked to move more than half a chord, puts the section back and throws. One node in, both codes design, XFOIL
   without ever meeting its tolerance in 30 steps (it wanders at round-off level) and with the larger differences above.
4. XFOIL's row for the last node of a sharp section (the bisector condition) uses the speed sensitivities of all nodes, those
   inside the segment included, where the other rows use the geometry sensitivities. It looks like an oversight; it is
   reproduced, because the parity was the target and its effect is confined to segments that reach the trailing edge.
5. The port converges in 2 to 3 steps where XFOIL takes 2 to 10 and in three cases prints no "converged" line at all: its
   last steps move at single-precision level, above its own tolerance on the free parameters.
6. Differences from XFOIL kept on purpose: the session starts from its own double-precision analysis (XFOIL from its
   single-precision one); `restore_mixed_airfoil!` puts back the speeds and free parameters of before the last design as
   well as the nodes (XFOIL's REST restores the buffer section and leaves its speed arrays as they were); after
   `reset_mixed_speed!` each code prescribes its own current speed, so that case is compared at the speed bound.
7. Three mistakes of mine on the way, all caught by the checks before anything was concluded: a `sed` replacement that ate a
   backslash in the function's signature; a first round-off experiment (a single-precision linear solve under double-precision
   residuals) that could not show anything and was replaced by the residual-error experiment; two wrong expectations in the
   first version of the package tests (a helper that reused a variable name, and smoothing assumed stronger than it is).

## What is left

Every analysis and design feature of XFOIL's menus that can be driven without a cursor is now in JXfoil: forced transition,
Mach number, fixed lift and the types, hinge moment, the geometry and point commands, NACA 5-digit sections and repanelling,
full-inverse design (MDES) and mixed-inverse design (QDES). Not ported, by their nature: XFOIL's CORN (stage 5c, finding 3)
and the cursor commands (MODI, CAMB: editing a curve by hand; the functions here take the new values as arrays instead).
Open from stages 2 and 3: an opt-in tightening of `_plateau_verification_consistent` (two-state points, rough lift curves
on sensitive transition). Open from stage 5b: the docstring of `xfoil_naca4_airfoil` says "identical panel coordinates";
measured, they are within 3e-6 chord along the outline. Nothing is committed or pushed.
