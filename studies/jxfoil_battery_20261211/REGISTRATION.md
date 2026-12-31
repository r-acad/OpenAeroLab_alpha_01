# W1.10: registered verification and validation battery for JXfoil and the Airfoil Lab CAD export

Maturity plan item W1.10 (`memory/project_docs/2026-12-11_MATURITY_PLAN.md`); the audit's reasoning in
`memory/project_docs/_records/2026-12-11_maturity/AUDIT_LEVELS.md`, section C6 and section 4 item 2.
Worker: the W1.10 battery worker (asked by the lead, 11 Dec 2026). Folder (permanent): `validation/jxfoil_battery_20261211/`;
scratch: `TEMP_DELETEABLE/jxfoil_battery_20261211/`. Times are Madrid time (machine clock minus 3428 s).

**Written 11 Dec 2026, finished 13:42 Madrid (reading of the sources from about 13:27), before any run of this battery.** What I had seen before writing: the plan and the audit,
the memory notes on JXfoil parity, dual derivatives and the NURBS designer, the parity record `validation/jxfoil_parity_20261207/README.md`
(the stage-by-stage gaps it reports), the JXfoil test file, A2.md and A2_flap3.md (JXfoil tripped at 0.01 c gives dC_L 0.1446 on the
NACA 66(mod)-312; the TN 2149 reading 0.236), the Ladson transcriptions and the TMR Ladson file, TN 2149's text, Table 1 and Figure 3
and the page of Figure 14(b) (looked at to locate it; nothing read off it yet). Tool checks only, no battery data: XFOIL's GDES FLAP on a
NACA 2412 (to learn the command sequence), the Gmsh/OpenCascade environment loading (gmsh 4.15.2). No JXfoil or XFOIL result on any
battery section or condition has been produced or looked at.

Software under test: JXfoil as on public `main` 5a48efd (`01_PUBLIC_PROJECT_REPOSITORY/third_party/JXfoil`, the working tree as found;
its `git status` is recorded at the start of the run); Airfoil Lab `apps/airfoil_web/src/geometry/nurbs_airfoil.jl` and
`nurbs_export.jl` of the same tree. Reference code: the native XFOIL 6.97 headless build
`Xfoil_code_2026_10_18_BASELINE/SCRATCH/build/bin/xfoil.exe` (HVRAT 0, one Ncrit), driven by the parity wrapper `xfoil_case.sh`
(`validation/jxfoil_parity_20261207/`: LOAD, PANE (160 panels), VISC, MACH, ITER 400, XTR) and, for flap geometry, GDES FLAP.

## 0. Common rules

- **Converged.** JXfoil: `provenance.converged == true`. XFOIL: the wrapper prints no "NOT CONVERGED" and no NaN note. A point that
  a code does not converge is left out of that code's statistics and counted. If more than 20 % of a check's points fail for a code,
  that check is a MISS for that code (robustness), whatever the others say.
- **Panels.** Both codes repanel to XFOIL's default 160 panels (XFOIL PANE; JXfoil `repanel=true`, its default). Ncrit 9 everywhere
  unless stated. Incidence sweeps start at 0 deg and march outwards (JXfoil `solve_coupled_polar_viscal(...; sweep_anchor=0.0)`;
  XFOIL: one session from 0 up, one from 0 down, each from the previous solution).
- **Same input.** Both codes read the same coordinate files, written once by this battery (Section 2.0).
- **Three readings per validation check**, each HIT or MISS:
  - **V (validation):** JXfoil against the measurement, by the absolute tolerance of the check.
  - **R (no worse than XFOIL):** JXfoil's error statistic <= XFOIL's own error statistic + the parity margin (0.002 in C_L,
    1 percentage point in relative C_D, 0.001 in C_m, 0.05 deg in angle). This is the fair reference the brief asks for: a port
    inherits XFOIL's physics, so a V MISS with an R HIT is XFOIL's model behaviour, not a port defect.
  - **XFOIL's own V** is computed with the same tolerance and reported beside JXfoil's (it is not a reading of JXfoil, but it is
    the reference that says whether the tolerance is fair).
- **Parity inside the validation envelope (P):** at every point both codes converge, with alpha <= 12 deg (beyond that the solution
  is known to be multi-branched in both codes): |dC_L| <= 0.002, |dC_D| <= max(1e-5, 1 % of C_D), |dC_m| <= 0.001. HIT if every
  such point meets all three. Points above 12 deg are reported, not read. Why 0.002: the parity record shows 0.0002-0.0003 on its
  batteries; ten times that leaves room for the seeded-start differences of long sweeps (the known two-state behaviour, parity
  README stage 2 finding 3) without hiding a real discrepancy, which would be at the 0.01 level.
- **Interpolation.** Models are run at the data's own incidences where the data are tabulated (Ladson); against digitised curves
  (TN 2149) they are run on a 1-deg grid and interpolated linearly to the digitised incidences.
- **Statistics.** "RMS" = root mean square of the point errors over the stated range; "max" = largest absolute point error.

## 1. Group A: verification (code to code)

**A1. JXfoil package tests.** `julia --project=third_party/JXfoil third_party/JXfoil/test/runtests.jl` (single process).
HIT if every test passes with no error. The count is recorded (427 expected from the 10 Dec merge note; a different count is a
recorded deviation, not a MISS). The testsets are classified (READING) as: XFOIL-referenced (numbers XFOIL printed), verification
against differences (dual derivatives against central differences or fine scans: self-referenced but a real check), and
regression or self-consistency only (bit identity, refusals, symmetry), so the "422 parity tests" count can be restated.

**A2. The solver parity batteries, both codes rerun now.** The forced-transition battery (`cases.txt`, 36 points, three sections,
Re 5e5-6e6) and the Mach battery (`cases_mach.txt`, 44 points), JXfoil by `battery.jl` / `battery_mach.jl` unchanged and XFOIL by
`xfoil_case.sh` (seq mode, the same incidence lists). Points XFOIL does not converge are left out (as on 7 Dec); the one recorded
two-state point (c9, Re 3e6, Mach 0.5, 2 deg: parity README stage 2 finding 3) is reported and left out of the reading, declared
here before the data. Tolerances (the 7 Dec gaps were 0.0002 in C_L, 1e-5 / 5e-6 in C_D, 5e-5 in C_m; the printed precision is
1e-4 / 1e-5 / 1e-4): forced transition |dC_L| <= 0.0003, |dC_D| <= 0.00002, |dC_m| <= 0.0002; Mach |dC_L| <= 0.0003,
|dC_D| <= 0.00001, |dC_m| <= 0.0001. HIT per battery if every compared point meets all three. Also read: the fresh XFOIL
numbers against the stored 7 Dec XFOIL files (`battery_xf.txt`, `battery_mach_xf.txt`): the reference must reproduce (HIT if equal
to the printed digits on every point converged both times).

**A3. Dual-derivative checks.**
- A3a: `validation/ks_paper_20261114/jxfoil_dual/test_inviscid.jl` (inviscid duals, three directions, against central differences
  h = 1e-3): HIT if the value parts equal the plain solve bit for bit and every relative difference <= 1e-4 (the O(h^2) truncation
  is about 1e-6 here; 1e-4 leaves the Float32 inviscid regions' noise).
- A3b: `test_viscous.jl naca 4` and `test_viscous.jl naca 10` (viscous restart on duals at Re 6e6, camber, thickness and incidence
  directions, against central differences at h and h/2): HIT if, for each direction, |dual - FD(h/2)| <= 2 % of |FD(h/2)|. If the
  two difference steps disagree with each other by more than 2 %, that direction is "FD-unresolved" and is not read (reported).
  The restart's own `cl_mismatch` must be below 1e-3.
- The package's own derivative testsets are read inside A1.

**A4. deflect_flap against XFOIL's GDES FLAP (gives the flap geometry an XFOIL reference; none exists in the tests).** Sections:
the NACA 0012 file, the NACA 65(2)-415 file and the NACA 66(mod)-312 file of Section 2.0; hinge x/c 0.75 at y/t 0.5; deflections
+5, -5 and +10 deg. XFOIL: LOAD, GDES, FLAP 0.75 999 0.5 delta, X (exec), SAVE (no repanelling). JXfoil:
`deflect_flap(af, 0.75, delta; arc=:xfoil, yhinge=0.5)` on the same file. Read per case:
- hinge point within 1e-5 (XFOIL prints 5 decimals), trailing edge within 2e-5 chord;
- outline distance: the larger of the two directed distances between the outlines (every node of one to the polyline of the other)
  <= 5e-5 chord;
- inviscid C_L at 0 deg of the two outlines, both solved by JXfoil (repanelled): |dC_L| <= 5e-4.
Why: XFOIL writes 7 significant digits in single precision and its SCHECK removes short segments, moving the polyline by about the
sagitta of a removed node (about 1e-5 on the hinge's short segments); 5e-5 chord is five times that and changes the inviscid lift by
a few 1e-4 at most. HIT per case if all three hold.

## 2. Group B: validation against measurements on disk

**2.0 Coordinate files** (written once to the folder `sections/`, read by both codes):
- `n0012.dat`: XFOIL's own NACA 0012 (command NACA 0012, SAVE before PANE): the standard equation with the 0.00252 c trailing edge,
  as the Ladson model (TMR: Ladson's model had the original blunt edge).
- `n652415.dat`: NACA 65(2)-415 from TN 2149 Table 1 (stations and ordinates in % chord, as printed), plus 7 points on the printed
  leading-edge circle (radius 1.505 % c, centre on the line of slope 0.168 through the nose) between the first upper (0.313) and
  first lower (0.687) stations, equally spaced in angle; sharp trailing edge (both ordinates 0 at 100 %).
- `n66.dat`: `tools/naca66mod312_a08.dat` of the private tree (A2's section) with a name line.
- Flapped outlines: JXfoil `deflect_flap(arc=:xfoil, yhinge=0.5)` written to files (`*_f5.dat`); XFOIL's GDES FLAP outlines
  (`*_f5_xf.dat`) for A4 and the cross-runs below.

**B1. NACA 0012, Ladson (TM 4074) at Re 6e6, Mach 0.15, transition fixed at 0.05 c** (TMR file
`_records/2026-10-01_naca0012/references/tmr_data/CLCD_Ladson_expdata.dat`: grits 80, 120 and 180, 51 rows, -4 to 19 deg; both codes
with XTR 0.05 0.05, run at every tabulated incidence).
- B1-L lift, |alpha| <= 10 deg (all three grits): RMS <= 0.03 and max <= 0.05.
- B1-S lift slope, least-squares line over -4 <= alpha <= 8 (all grits together vs the model at the same incidences): within 5 %.
- B1-D drag, |alpha| <= 8 deg: RMS relative error <= 8 %, max <= 15 %.
- B1-X maximum lift: the model's largest converged C_L over the run incidences against the mean of the three grits' maxima
  (1.6116, 1.6347, 1.6219): within 10 %. The incidence of the maximum is reported.
- B1-P parity (Section 0).
Tolerance reasoning: McCroskey (1987) puts this data set's accuracy at about +-2 % in lift and +-0.0005 in drag (6 % at C_D 0.008);
the three grits themselves spread by about 0.01 in lift at 10 deg; the wall correction is about 2 %. An integral boundary-layer
code is expected within a few percent in attached lift and slope and within some 5-8 % in tripped drag; I set the lift band at
about 3 % of C_L at 10 deg (RMS) with a 5 % worst point, the drag band above the data's own 6 % so that a HIT means "within the
measurement's uncertainty plus a small model allowance". Maximum lift of an integral method on a section with mixed trailing-edge
and leading-edge stall is a known weak point: 10 %.

**B2. NACA 0012, Ladson at Re 2e6 and 3.99e6 tripped (Table IX, No. 80 grit), and Re 2e6 free (Table I), Mach 0.15**
(`_records/2026-10-09_air_validation/refs/ladson_tm4074_polars_re2e6_re4e6_transcribed.txt`: three polars of 13-14 rows to
15.3 deg, transcription checked by the printed l/d). Tripped: XTR 0.05; free: Ncrit 9.
- B2-L lift |alpha| <= 10: RMS <= 0.03, max <= 0.05 (each polar).
- B2-S slope over -4..8: within 5 % (each polar).
- B2-D drag |alpha| <= 8: tripped RMS <= 8 %, max <= 15 %; free RMS <= 12 %, max <= 20 % (free transition adds the unknown
  receptivity of the tunnel: Ncrit 9 is the conventional value, not a measured one; Ncrit 7 and 11 are run as a descriptive
  sensitivity for the free polar).
- B2-F the Table I free rows at Re 3.94e6, 5.97e6, 8.86e6 (1 Oct transcription, alpha about 0 and 10): lift at about 10 deg within
  0.05, drag at about 0 deg within 20 %, each row.
- B2-P parity (Section 0).

**B3. Pitching moment, Ladson rows near 10 deg** (1 Oct transcription; c_m about c/4 from surface pressures): Table IX Re 2.00e6
(10.24, 0.0112), Re 3.99e6 (10.19, 0.0069), Re 5.95e6 80 grit (10.12, 0.0052), Table XI Re 6.00e6 120 grit (10.10, 0.0049),
Table XIII Re 5.95e6 180 grit (10.18, 0.0050), Table I free Re 2.00e6 (10.15, 0.0120), 3.94e6 (10.02, 0.0071), 5.97e6 (10.18,
0.0070), 8.86e6 (10.30, 0.0080). Rows near 0 deg are not used (zero by symmetry) and rows near 15 deg are near stall. Each row:
|dC_m| <= 0.006, run at the row's incidence and Re (tripped rows XTR 0.05). HIT if every row holds. Reason: the moment of a
symmetric section at 10 deg is a small difference quantity (0.005-0.012 here, varying by 0.007 with Reynolds number and trip); a
band of 0.006 accepts the right sign and size but not a reversed trend. No better moment data for these sections exist on disk.

**B4. NACA 65(2)-415 with a 0.25 c plain flap, TN 2149 (Horton, Racisz and Paradiso 1950; local
`docs/references/2026-12-10_plain_flap_data/ntrs_19930082766.pdf`)**, Re 2.2e6, Langley two-dimensional low-turbulence tunnel, 2-ft
chord, slots sealed (C_Q = 0, circles), flap 0 and 5 deg (Figures 13(a), 13(b) smooth; 14(a), 14(b) rough: standard roughness,
0.011-in grains over 0.08 c from the leading edge). Mach 0.15 for the models (from Re 2.2e6 at 2 ft in sea-level air: about 53 m/s;
the report gives no Mach number). Flap: hinge x/c 0.75 (Figure 3: 0.750 c to the flap, 0.25 c flap), y/t 0.5 (the report's hinge
height is not given: a sensitivity at y/t 0.3 and 0.7 is descriptive). Rough = XTR 0.05 on both sides (inside the grit band and
away from the nose, where a strip is lost once the stagnation point passes it: parity README stage 1 finding 2); smooth = free
transition, Ncrit 9.
- **Digitising (done after this registration, before any model run on this section):** pages rendered by `pdftoppm` at 400-600 dpi,
  the C_Q = 0 circles of the lift curve (alpha -8 to the stall) and of the profile-drag polar read by eye against the printed grid,
  recorded with the grid spacing in `data/tn2149_digitised.txt`. Declared reading uncertainty: +-0.015 in c_l, +-0.25 deg in alpha,
  +-0.0004 in c_d (about a fifth of the smallest grid division at the rendered scale; corrected in the data file if the grid turns out
  coarser). A2_flap3's own reading (rough 0.303 and 0.539 at alpha 0; smooth 0.367 and 0.665) is shown beside mine.
- B4-L lift, -6 <= alpha <= 8 (each of the four curves): RMS <= 0.04 and max <= 0.07 (the B1 band widened by the reading
  uncertainty).
- B4-Z zero-lift angle (linear fit over -6..4, each curve): within 0.5 deg.
- B4-S slope over -4..6: within 7 %.
- B4-D profile drag against c_l over 0 <= c_l <= 0.8: rough RMS <= 10 %, max <= 20 %; smooth RMS <= 15 %, max <= 25 % (the smooth
  6-series bucket hangs on the laminar run, i.e. on Ncrit, the tunnel's turbulence and the model's waviness).
- **B4-F the flap increment** dc_l = c_l(5 deg) - c_l(0 deg) at alpha 0 (the data interpolated on each curve): rough
  |dc_l(model) - dc_l(data)| <= 0.04, smooth <= 0.045. Reason: 15 % of the measured increment (about 0.035 rough, 0.045 smooth)
  combined with the reading uncertainty of a difference of two read points (0.02); the A2 gates used the same 15 %.
- XFOIL runs on its own GDES FLAP outline (main) and on JXfoil's outline (cross-run); JXfoil on its own outline (main) and on
  XFOIL's (cross-run). The cross-runs separate geometry from solver; they are descriptive.

**B5. Why JXfoil read 39 % low on a flap increment (the audit's point), and whether XFOIL does the same.** A2 compared JXfoil on the
NACA 66(mod)-312 (Re 3e6, Mach 0.15, XTR 0.01, flap 0.75/5 deg: dC_L 0.1446) with data on a different section (TN 2149's
65(2)-415, 0.236): -39 %.
- **B5-1 (is it XFOIL's behaviour too?).** Both codes on A2's configuration exactly (n66, Re 3e6, Mach 0.15, XTR 0.01 0.01, JXfoil's
  flapped outline in both, alpha 0). Rule: |dC_L(XFOIL) - dC_L(JXfoil)| <= 0.005 -> YES, it is XFOIL's behaviour (the port is
  faithful there); otherwise NO, and the difference is a JXfoil matter to be diagnosed. Also JXfoil's value must reproduce A2's
  0.14458 to 0.0005 (the record reproduces).
- **B5-2 (why), single-factor chain, both codes, increments at alpha 0:** c0 = A2 (n66, Re 3e6, XTR 0.01); c1 = n66, XTR 0.05;
  c2 = n66, free; c3 = 65(2)-415, Re 2.2e6, XTR 0.01; c4 = 65(2)-415, XTR 0.05 (= B4 rough); c5 = 65(2)-415, XTR 0.08;
  c6 = 65(2)-415 free (= B4 smooth); with inviscid increments beside them. Reading rules (registered now):
  - "section mismatch explains the 39 %": c4 (JXfoil) meets B4-F (within 0.04 of the rough data) while c0 is 0.09 below it;
  - "the 0.01 c trip is a material part": |c1 - c0| > 0.04 or |c4 - c3| > 0.04;
  - "trip-position sensitive inside the grit band": |c5 - c4| > 0.04 (then the rough comparison is not decisive);
  - if c4 (JXfoil) misses B4-F as well, the 39 % is not (only) the section: XFOIL-class physics under-predicts this flap when tripped.
  Expectation (fixed now): YES for B5-1 (0.9); c4 within B4-F: 0.5.

**B6. Panel count (solution verification, descriptive, not read as HIT/MISS).** JXfoil at 120, 160, 240 and 320 panels
(`repanel_airfoil(af; npan)` then `repanel=false`): NACA 0012 Re 6e6 XTR 0.05 at 4 and 10 deg (C_L, C_D, C_m), and the 65(2)-415
rough flap increment. Reported as the spread against 320; flagged in the reading if a spread exceeds a quarter of the
corresponding validation tolerance (then the 160-panel comparisons carry a stated discretisation part).

**Not available on disk (stated, not run):** NACA 4412 measurements. The TMR 2DN44 folder `_records/2026-10-09_air_validation/refs/
tmr_4412/data` is empty and the local TR 824 scan cited by the 9 Oct notes (`S0903_RUNS/naca0012_references/`) no longer exists.
Nothing is downloaded.

## 3. Group C: the Airfoil Lab CAD export

Three NURBS definitions made with Airfoil Lab's own server functions (`AirfoilNurbs`), exported by its own exporter
(`AirfoilNurbsExport.step_text`, `iges_text`, the functions behind the `/api/nurbs/export` route) at chord 1000 mm:
- S1: NACA 4412 (JXfoil `naca4_airfoil(4412)`) fitted by `fit_outline` (degree 4, 15 control points: the designer's defaults),
  trailing edge closed by `set_trailing_edge(S, 0)`;
- S2: the NACA 65(2)-415 of Section 2.0 fitted at degree 5 with 19 control points, trailing edge opened to 0.004 c
  (`set_trailing_edge(S, 0.004)`: the open-edge path with its base segment);
- S3: an optimiser section (`validation/ks_paper_20261114/stage21_design/opt/k22_m015a`, last iteration, param=spline) exported by
  the hand-off tool `nurbs_definition.jl from-iteration` (the app's exporter on the optimiser's curve).
Each as STEP and IGES, section only (span 0) and extruded (span 500 mm): 12 files. Read back by OpenCascade through Gmsh (the
Gmsh environment `TEMP_DELETEABLE/gmsh_check`, gmsh 4.15.2 with OCC) by a copy of `nurbs_cad_check.jl` extended in this folder
(`cad_roundtrip.jl`): denser sampling (20001 points per curve) and the reverse direction (design-curve points projected onto the
CAD curve by OpenCascade's closest point).
- C-dev: the largest distance between the CAD curve(s) and the defining curve, both directions, every curve of section length
  (both copies in an extrusion) <= 1e-6 mm at chord 1000 mm (1e-9 chord). Reason: the exporter writes 16-17 significant digits
  (`%.16E` STEP, `%.15E` IGES), so an exact round trip leaves about 1e-12 mm; OpenCascade's own confusion tolerance is 1e-7 mm;
  anything above 1e-6 mm means a different curve (knots, degree or control points changed on the way), not rounding.
- C-struct: the structural checks of `nurbs_cad_check.jl` (section curve present; base segment of an open edge; one closed volume
  for a STEP extrusion and the right surfaces for IGES; face areas within 0.2 % by OpenCascade's quadrature; meshed volume equal to
  area x span within 0.2 %; bounding box).
HIT per file if both hold. Descriptive: the distance of each defining curve from the coordinates it was fitted to (a property of the
fit, not of the export).

## 4. Expectations (fixed now)

A1 HIT 0.9; A2 HIT 0.85 each; A3 HIT 0.8; A4 HIT 0.6 (SCHECK and the closing-side treatment may differ). B1-L 0.7, B1-S 0.6,
B1-D 0.7, B1-X 0.6, P 0.8; B2 similar, free drag 0.5; B3 0.6; B4-L 0.6, B4-F rough 0.5, smooth 0.6; B5-1 YES 0.9; C 0.9.

## 5. Repeatability

One Julia entry script, `run_battery.jl` in this folder (not committed), runs every group, writes its raw outputs to `out/`, applies
the rules above and prints the HIT/MISS table; exit code 0 only if every registered HIT/MISS reading is HIT (option
`--against-reading` instead compares the outcomes with the recorded reading of `READING.md`, so a reproduction can be checked even
where the registered reading is a MISS). Deviations from this registration and my own errors go to `READING.md`, dated.
