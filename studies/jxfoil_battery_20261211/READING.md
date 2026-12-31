# W1.10: reading of the registered JXfoil / Airfoil Lab CAD battery

Registration: `REGISTRATION.md` (this folder, finished 13:42 Madrid on 11 Dec 2026, before any run). Raw outputs: `out/`;
the reading as machine lines: `out/readings.txt`; the reading's printout: `out/reading_tables.txt`. Pictures:
`jxfoil_battery_naca0012.png`, `jxfoil_battery_flap.png`. Entry script: `run_battery.jl` (not committed). Times are Madrid time
(machine clock minus 3428 s). Software: public `main` 5a48efd, JXfoil and the Airfoil Lab geometry files clean
(`out/git_state.txt`); XFOIL 6.97 headless build of the private tree.

Written 11 Dec 2026 by the W1.10 battery worker, between about 14:55 and 16:15 Madrid. The text was begun on the first set of XFOIL outputs
and then read again in full on the final outputs of the D9 rerun, which finished at 15:14:22. Every number here comes from those final
outputs (`out/read.log`, read at 15:16:33). The entry script then reproduced the whole battery (Section 10).

## 1. The registration in brief

Four groups, read by rules written before any data (Section 0 of the registration):
- **A, verification (code to code).** A1 the JXfoil package tests (427), with each test classified as XFOIL-referenced, derivative
  verification or regression only; A2 the forced-transition and Mach parity batteries rerun in both codes (tolerances 3e-4 in C_L,
  1e-5 to 2e-5 in C_D, 1e-4 to 2e-4 in C_m), and fresh XFOIL against the stored 7 Dec numbers; A3 dual derivatives against central
  differences (inviscid: relative difference <= 1e-4; viscous restart: <= 2 % against FD(h/2), FD-unresolved directions not read);
  A4 `deflect_flap` against XFOIL's GDES FLAP (hinge 1e-5, trailing edge 2e-5, outline distance 5e-5 chord, inviscid C_L 5e-4).
- **B, validation against measurements on disk, JXfoil and native XFOIL side by side.** Each check read three ways: V (JXfoil against
  the data, absolute band), R (JXfoil no worse than XFOIL plus a parity margin) and XFOIL's own V (reported); P (parity of the two
  codes inside the envelope, alpha <= 12). B1 NACA 0012 Ladson Re 6e6 tripped (lift RMS 0.03 / max 0.05, slope 5 %, drag 8 % / 15 %,
  C_Lmax 10 %); B2 Ladson Re 2e6 and 3.99e6 tripped and 2e6 free, plus the Table I free rows; B3 pitching moment near 10 deg
  (|dC_m| <= 0.006 per row); B4 NACA 65(2)-415 with a 0.25 c plain flap, TN 2149, rough and smooth, flap 0 and 5 deg (lift, zero-lift
  angle, slope, drag, and the flap increment within 0.04 rough / 0.045 smooth); B5 why the A2 flap increment read 39 % low (is it
  XFOIL's behaviour: |dXF - dJX| <= 0.005; then a single-factor chain c0..c6); B6 panel count (descriptive).
- **C, the Airfoil Lab CAD export.** Three NURBS sections (NACA 4412 degree 4; NACA 65(2)-415 degree 5 with a 0.004 c open edge; the
  last optimiser iteration of k22_m015a), each as STEP and IGES, section and 500 mm extrusion (12 files), read back by OpenCascade
  through Gmsh: deviation from the defining curve <= 1e-6 mm at chord 1000 mm in both directions, plus the structural checks of
  `nurbs_cad_check.jl`.
- Robustness: more than 20 % non-converged points in a check is a MISS for that code.

## 2. The HIT/MISS table

| check | JXfoil (V, or the check itself) | R: JXfoil no worse than XFOIL | XFOIL's own V (reported) |
|---|---|---|---|
| A1 | HIT |  |  |
| A2-FT | HIT |  |  |
| A2-FT-ref | HIT |  |  |
| A2-Mach | HIT |  |  |
| A2-Mach-ref | HIT |  |  |
| A3a | MISS |  |  |
| A3b-4deg | HIT |  |  |
| A3b-10deg | HIT |  |  |
| A4 n0012 +5 | MISS |  |  |
| A4 n0012 -5 | MISS |  |  |
| A4 n0012 +10 | MISS |  |  |
| A4 n652415 +5 | MISS |  |  |
| A4 n652415 -5 | MISS |  |  |
| A4 n652415 +10 | MISS |  |  |
| A4 n66 +5 | MISS |  |  |
| A4 n66 -5 | MISS |  |  |
| A4 n66 +10 | MISS |  |  |
| B1-L | MISS | HIT | MISS |
| B1-S | MISS | HIT | MISS |
| B1-D | HIT | HIT | HIT |
| B1-X | HIT | HIT | MISS |
| B1-P | HIT |  |  |
| B2 IX 2.00e6-L | MISS | HIT | MISS |
| B2 IX 2.00e6-S | MISS | HIT | MISS |
| B2 IX 2.00e6-D | HIT | HIT | HIT |
| B2 IX 3.99e6-L | MISS | HIT | MISS |
| B2 IX 3.99e6-S | MISS | HIT | MISS |
| B2 IX 3.99e6-D | HIT | HIT | HIT |
| B2 I 2.00e6 free-L | MISS | HIT | MISS |
| B2 I 2.00e6 free-S | MISS | HIT | MISS |
| B2 I 2.00e6 free-D | HIT | HIT | HIT |
| B2-F L4f -0.04 | MISS | HIT | MISS |
| B2-F L4f 10.02 | MISS | HIT | MISS |
| B2-F L6f 0.05 | MISS | HIT | MISS |
| B2-F L6f 10.18 | MISS | HIT | MISS |
| B2-F L9f -0.10 | HIT | HIT | HIT |
| B2-F L9f 10.30 | MISS | HIT | MISS |
| B2-P | HIT |  |  |
| B3 | MISS | HIT | MISS |
| B4-L rough0 | MISS | HIT | MISS |
| B4-Z rough0 | HIT | HIT | HIT |
| B4-S rough0 | MISS | HIT | MISS |
| B4-D rough0 | MISS | HIT | MISS |
| B4-L rough5 | MISS | HIT | MISS |
| B4-Z rough5 | HIT | HIT | HIT |
| B4-S rough5 | HIT | HIT | HIT |
| B4-D rough5 | MISS | HIT | MISS |
| B4-L smooth0 | HIT | HIT | HIT |
| B4-Z smooth0 | HIT | HIT | HIT |
| B4-S smooth0 | HIT | HIT | HIT |
| B4-D smooth0 | HIT | HIT | HIT |
| B4-L smooth5 | HIT | HIT | HIT |
| B4-Z smooth5 | HIT | HIT | HIT |
| B4-S smooth5 | HIT | HIT | HIT |
| B4-D smooth5 | HIT | HIT | HIT |
| B4-F rough | MISS | HIT | MISS |
| B4-F smooth | HIT | HIT | HIT |
| B4-P (flap 0, same file) | HIT |  |  |
| B5-1 | YES |  |  |
| B5-1 reproduces A2 | HIT |  |  |
| C s1_span0.stp | HIT |  |  |
| C s1_span0.igs | HIT |  |  |
| C s1_span500.stp | HIT |  |  |
| C s1_span500.igs | HIT |  |  |
| C s2_span0.stp | MISS |  |  |
| C s2_span0.igs | MISS |  |  |
| C s2_span500.stp | MISS |  |  |
| C s2_span500.igs | MISS |  |  |
| C s3_span0.stp | HIT |  |  |
| C s3_span0.igs | HIT |  |  |
| C s3_span500.stp | MISS |  |  |
| C s3_span500.igs | MISS |  |  |

110 registered readings: 74 HIT (or YES), 36 MISS (or NO).

## 3. Group A: verification

### A1, the package tests: HIT
427 tests in 18 testsets pass, no failure or error, exit 0 (`out/A1_runtests.txt`; 427 expected). Classification, by my reading of
each `@test` (a test inside a loop counted once per iteration, as the test runner counts it):

| testset | XFOIL-referenced | derivative verification | regression / self-consistency / refusal |
|---|---:|---:|---:|
| dual numbers: plain path bitwise | 0 | 0 | 4 |
| dual airfoil | 0 | 0 | 5 |
| viscous restart | 0 | 1 | 4 |
| plain flap (deflect_flap) | 0 | 3 | 15 |
| hinge moment | 8 | 0 | 11 |
| inviscid derivatives | 0 | 12 | 0 |
| forced transition | 24 | 0 | 29 |
| viscous derivatives, forced transition | 0 | 2 | 2 |
| inviscid derivatives, Mach | 0 | 12 | 4 |
| Mach | 27 | 0 | 21 |
| viscous derivatives, Mach | 0 | 2 | 2 |
| fixed lift | 17 | 0 | 29 |
| hinge derivatives | 0 | 6 | 2 |
| geometry tools | 28 | 8 | 14 |
| NACA 5-digit / repanel | 10 | 0 | 8 |
| point commands | 18 | 4 | 17 |
| MDES (full inverse) | 17 | 0 | 17 |
| QDES (mixed inverse) | 20 | 0 | 24 |
| **total (427)** | **169** | **50** | **208** |

So the "422 parity tests" of the 10 Dec note restate as 169 tests against numbers XFOIL printed, 50 derivative checks against
differences, and 208 regression, symmetry, bit-identity or refusal tests. The plain flap testset has no XFOIL reference (A4 adds one).

### A2, the parity batteries rerun: HIT (all four readings)
| battery | compared | left out | largest abs dC_L / dC_D / dC_m | tolerance | reading |
|---|---:|---|---|---|---|
| forced transition (`cases.txt`) | 35 | 1 (XFOIL not converged) | 0.0002 / 0.00001 / 0.0001 | 3e-4 / 2e-5 / 2e-4 | HIT |
| Mach (`cases_mach.txt`) | 38 | 5 (XFOIL not converged), 1 declared (c9 Re 3e6 M 0.5 2 deg) | 0.0002 / 0.00000 / 0.0000 | 3e-4 / 1e-5 / 1e-4 | HIT |
| fresh XFOIL vs stored 7 Dec, forced transition | 35 of 35 equal to the printed digits | | | equal | HIT |
| fresh XFOIL vs stored 7 Dec, Mach | 39 of 39 equal | | | equal | HIT |

### A3, dual derivatives: A3a MISS by the letter (a fault of my tolerance, not of the derivatives); A3b HIT at 4 and 10 deg
- **A3a** (`test_inviscid.jl`): the value parts are bit-identical to the plain solve (C_L 0.6032899618 both), but the relative
  differences to the central difference at h = 1e-3 are 5.3e-2, 2.2e-2 and 1.1e-3 against the registered 1e-4: **MISS**.
  Diagnosis (scratch `dbg_a3a.jl`, descriptive, after the reading): in the default precision the inviscid solve runs partly in
  Float32 and the central difference is noise-dominated at every step: direction 1 gives 0.0541, 0.0601, 0.0535, -0.073, -0.475,
  0.290 at h = 1e-2 ... 3e-5, against a dual of 0.0563407. In verification precision (the package's Float64 path, selected by
  overloading `JXfoil._ptype(::Type{Float32}, ...)`) the dual and the central difference agree to the 7 printed digits at every step
  from 1e-2 to 3e-5, with and without repanelling (direction 1: 0.0563751 both; direction 2: 0.1248891 both). The default-precision
  dual differs from that exact value by 6.1e-4 (direction 1) and 5.1e-5 (direction 2) relative: that is the Float32 rounding of the
  default path, not a derivative error. The registered reference (a central difference in default precision) cannot resolve 1e-4;
  my registration assumed it could (own error E5).
- **A3b** (`test_viscous.jl`, viscous restart on duals at Re 6e6): 4 deg restart mismatch 6.0e-8; camber dual vs FD(h/2) 0.31 %,
  incidence 1.02 %, thickness FD-unresolved (FD(h) and FD(h/2) differ by 27 %: 0.0178 vs 0.0245; dual 0.0291): **HIT**. 10 deg:
  mismatch 3.6e-7; camber 0.02 %, incidence 0.04 %, thickness FD-unresolved (12.8 %; dual -0.1048 between FD(h) -0.1015 and
  FD(h/2) -0.1164): **HIT**. The thickness direction is not verified by central differences at these steps in either case.

### A4, deflect_flap against GDES FLAP: MISS on all nine cases (outline distance), one real defect
| case | dhinge | dTE | outline distance JX->XF / XF->JX (chord) | inviscid C_L JX / XF outline, d | reading |
|---|---|---|---|---|---|
| NACA 0012 +5 | 2.1e-9 | 4.0e-8 | 1.89e-4 / 2.85e-5 | 0.37145 / 0.37145, -0.00001 | MISS |
| NACA 0012 -5 | 2.1e-9 | 4.0e-8 | 1.89e-4 / 2.85e-5 | -0.37155 / -0.37143, -0.00012 | MISS |
| NACA 0012 +10 | 2.1e-9 | 4.0e-8 | 2.28e-4 / 1.69e-4 | 0.74046 / 0.74126, -0.00080 | MISS |
| 65(2)-415 +5 | 7.7e-6 | 5.1e-7 | 5.59e-4 / 3.61e-4 | 0.76947 / 0.76983, -0.00036 | MISS |
| 65(2)-415 -5 | 7.7e-6 | 8.6e-7 | 6.80e-4 / 3.01e-4 | -0.26725 / 0.02427, **-0.29152** | MISS |
| 65(2)-415 +10 | 7.7e-6 | 1.2e-6 | 8.89e-4 / 8.33e-4 | 1.13772 / 1.13803, -0.00031 | MISS |
| 66(mod)-312 +5 | 5.7e-6 | 7.7e-7 | 4.97e-4 / 1.33e-5 | 0.66299 / 0.66314, -0.00015 | MISS |
| 66(mod)-312 -5 | 5.7e-6 | 7.2e-7 | 2.55e-4 / 2.37e-5 | -0.09230 / -0.09248, +0.00019 | MISS |
| 66(mod)-312 +10 | 5.7e-6 | 1.6e-6 | 6.24e-4 / 1.37e-4 | 1.03711 / 1.03677, +0.00034 | MISS |

Hinge and trailing edge hold everywhere (limits 1e-5 and 2e-5). The outline distances (limit 5e-5) are 1.9e-4 to 8.9e-4 chord, all at
the hinge (x/c 0.748-0.757): JXfoil starts its opening-side arc at the surface point on the hinge line, XFOIL at the foot of the normal
from the hinge and with its own spline breaks, so the two outlines differ over the arc by a few 1e-4. That changes the inviscid lift by
at most 3.6e-4 except in two cases, NACA 0012 +10 (-8.0e-4) and the 65(2)-415 at -5 deg (-0.2915): both are a fold of JXfoil's
closing side (Section 6, D-1).

## 4. Group B: validation

The XFOIL side was read twice. The first XFOIL outputs came through the parity wrapper `xfoil_case.sh`, whose output filter misses
XFOIL's line `a =-10.000` (Section 6, D-3); the battery now sends the wrapper's commands from Julia and reads the output with the
wrapper's rules plus the corrected alpha field (`xf_runs.jl`, self-test `out/xf_selftest.txt`: identical lines above -10 deg; below,
the same C_m, C_D, transition and iteration fields with the wrapper's stale alpha and C_L). Every reading below is on the corrected
XFOIL outputs (deviation D9). Only B4's lowest incidences changed.

### B1-B3, NACA 0012 (Ladson)
| check | JXfoil V | R | XFOIL V | values (JXfoil; XFOIL where different) |
|---|---|---|---|---|
| B1-L Re 6e6 tripped | MISS | HIT | MISS | lift RMS 0.0332, max 0.0634 (bands 0.03 / 0.05); the model above the data, most near 10 deg |
| B1-S | MISS | HIT | MISS | slope 0.1158 vs 0.1088 /deg (+6.4 %; band 5 %) |
| B1-D | HIT | HIT | HIT | drag RMS 3.0 %, max 5.9 % |
| B1-X | HIT | HIT | MISS | C_Lmax 1.748 at 18.2 deg vs 1.623 (+7.7 %); XFOIL 1.473 at 13.3 deg (-9.3 %) with 17 of 50 points missing |
| B1-P | HIT | | | 27 points, largest dC_L 0.0000, dC_D 0.06 %, dC_m 0.0001 |
| B2 IX 2.00e6 tripped L / S / D | MISS / MISS / HIT | HIT x3 | MISS / MISS / HIT | lift RMS 0.0445 max 0.0904; slope +8.9 %; drag RMS 2.2 % max 3.7 % |
| B2 IX 3.99e6 tripped L / S / D | MISS / MISS / HIT | HIT x3 | MISS / MISS / HIT | lift RMS 0.0376 max 0.0682; slope +7.7 %; drag RMS 2.7 % max 4.7 % |
| B2 I 2.00e6 free L / S / D | MISS / MISS / HIT | HIT x3 | MISS / MISS / HIT | lift RMS 0.0437 max 0.0930; slope +7.2 %; drag RMS 10.2 % max 16.2 % (bands 12 / 20 %) |
| B2-F Table I free rows | 1 HIT, 5 MISS | HIT x6 | same | drag at about 0 deg -22.5 % (3.94e6), -21.6 % (5.97e6), -19.5 % (8.86e6, HIT); lift at about 10 deg +0.081, +0.077, +0.058 (band 0.05) |
| B2-P | HIT | | | 35 points, largest dC_L 0.0001, dC_D 0.08 %, dC_m 0.0000 |
| B3 moment near 10 deg | MISS | HIT | MISS | every model C_m below the data; tripped rows -0.0024 to -0.0047 (inside 0.006), free rows -0.0063 to -0.0076 (outside) |

Descriptive (free polar at 2e6, JXfoil): Ncrit 7 gives drag RMS 4.9 % (max 8.2 %), Ncrit 11 14.9 % (22.8 %): the free-transition drag
hangs on the unknown receptivity, as registered.

The pattern: every lift-curve and slope MISS on the NACA 0012 is shared by XFOIL to the fourth decimal (R HIT everywhere). Both codes
put the attached lift slope 6-9 % above Ladson's and so the lift at 8-10 deg 0.05-0.09 above it; tripped drag is within 3 % RMS;
free drag near zero lift is 20-22 % low at Re 3.9e6-6e6, consistent with laminar runs at Ncrit 9 longer than the tunnel's (at 2e6,
Ncrit 7 cuts the free-polar drag error from 10.2 % to 4.9 % RMS). This is the behaviour of the XFOIL model on these data, not a port
defect. One reservation against the lift bands: the data carry a wall correction of about 2 % (registration B1 reasoning), which is
less than the slope excess. The bands were set before the data and are kept.

### B4, NACA 65(2)-415 with the plain flap (TN 2149, Re 2.2e6)
Run on a 1-deg grid (rough -10..16, smooth -12..20) and interpolated to the digitised incidences. Converged points: JXfoil 27/27
(rough, both flaps), 33/33 (smooth flap 0), 30/33 (smooth flap 5: 18-20 deg left as unverified branches); XFOIL 26/27 (rough
flap 0: 16 deg), 25/27 (rough flap 5: 15 and 16 deg, both with the NaN cascade in the transition check), 33/33 (smooth flap 0),
32/33 (smooth flap 5: -3 deg).

| curve | B4-L lift -6..8 (RMS / max; 0.04 / 0.07) | B4-Z zero-lift angle (0.5 deg) | B4-S slope -4..6 (7 %) | B4-D drag at 0 <= c_l <= 0.8 | R (all four) | XFOIL's V (L, Z, S, D) |
|---|---|---|---|---|---|---|
| rough, flap 0 | MISS 0.0445 / 0.0720 | HIT -2.78 vs -2.83 | MISS +9.3 % | MISS 19.0 % / 21.6 % (10 / 20) | HIT | MISS, HIT, MISS, MISS (same numbers) |
| rough, flap 5 | MISS 0.0753 / 0.1179 | HIT -5.69 vs -5.40 | HIT +4.6 % | MISS 23.3 % / 30.2 % | HIT | MISS 0.0741 / 0.1174, HIT -5.70, HIT +4.3 %, MISS 23.4 % / 30.0 % |
| smooth, flap 0 | HIT 0.0173 / 0.0314 | HIT -3.12 vs -3.19 | HIT +2.9 % | HIT 11.5 % / 14.8 % (15 / 25) | HIT | HIT x4 (same numbers) |
| smooth, flap 5 | HIT 0.0342 / 0.0542 | HIT -6.34 vs -6.32 | HIT +1.5 % | HIT 7.1 % / 9.1 % | HIT | HIT 0.0365 / 0.0554, HIT -6.44, HIT -1.3 %, HIT 12.2 % / 19.1 % |

| flap increment at alpha 0 (B4-F) | JXfoil | XFOIL | data | V | R | XFOIL's V |
|---|---|---|---|---|---|---|
| rough (band 0.04) | 0.2920 | 0.2907 | 0.2440 | MISS (+0.048) | HIT | MISS (+0.047) |
| smooth (band 0.045) | 0.3477 | 0.3489 | 0.3157 | HIT (+0.032) | HIT | HIT (+0.033) |

B4-P (parity of the two codes on the flap-0 polars, alpha <= 12, D4): HIT. 48 points converged in both codes; the largest
|dC_L| is 0.0010, |dC_D|/C_D 0.43 % and |dC_m| 0.0003, with none outside. (With the wrapper's alpha <= -10 misreading, D9 and
D-3, this read MISS. It was an instrument error.) Descriptive: the cross-runs (each code on the other's flapped outline) give
increments 0.2921 (XFOIL on JXfoil's) and 0.2906 (JXfoil on XFOIL's) rough, 0.3477 and 0.3489 smooth. So the 0.0013 between the
codes' main increments comes from the outline (D-2), not the solver. The hinge height matters by +-0.002 (rough increment
0.2935 / 0.2920 / 0.2901 at y/t 0.3 / 0.5 / 0.7).

Reading: the smooth section is a clean HIT in every respect for both codes; the rough section misses on lift-curve RMS (the slope is
9 % steep at flap 0), on drag (both codes 19-23 % low against the grit-roughened model, whose grains add drag a trip strip does not
model) and on the flap increment (+0.048). Every miss is XFOIL's too (R HIT throughout).

### B5, the flap increment that read 39 % low: the finding
**B5-1: YES, it is XFOIL's behaviour.** On A2's configuration exactly (NACA 66(mod)-312, Re 3e6, Mach 0.15, XTR 0.01, JXfoil's
flapped outline in both codes) XFOIL gives 0.1446 and JXfoil 0.1446 (difference below 1e-4; rule 0.005), and JXfoil reproduces A2's
0.14458 (0.14457): **HIT**.

**B5-2, the single-factor chain (flap increment at alpha 0, both codes on JXfoil's outline; inviscid increment beside):**

| link | configuration | JXfoil | XFOIL | inviscid | share of inviscid kept |
|---|---|---:|---:|---:|---:|
| c0 | n66, Re 3e6, XTR 0.01 (A2) | 0.1446 | 0.1446 | 0.3825 | 0.38 |
| c1 | n66, XTR 0.05 | 0.1465 | 0.1464 | 0.3825 | 0.38 |
| c2 | n66, free (Ncrit 9) | 0.3538 | 0.3538 | 0.3825 | 0.92 |
| c3 | 65(2)-415, Re 2.2e6, XTR 0.01 | 0.2890 | 0.2891 | 0.3771 | 0.77 |
| c4 | 65(2)-415, XTR 0.05 (= B4 rough) | 0.2920 | 0.2921 | 0.3771 | 0.77 |
| c5 | 65(2)-415, XTR 0.08 | 0.2944 | 0.2945 | 0.3771 | 0.78 |
| c6 | 65(2)-415, free (= B4 smooth) | 0.3477 | 0.3477 | 0.3771 | 0.92 |
| data | TN 2149 at alpha 0: rough 0.244, smooth 0.316 (my reading; A2_flap3's rough 0.236) | | | | |

Reading by the registered rules: "section mismatch explains the 39 %" reads **false**, because c4 overshoots the B4-F band (+0.048
against 0.04) although c0 is 0.099 below the data; "the 0.01 c trip is a material part" **false** (|c1 - c0| 0.0019, |c4 - c3|
0.0030); "trip-position sensitive inside the grit band" **false** (|c5 - c4| 0.0024); c4 misses B4-F, so by the registered wording the
39 % is "not (only) the section", but the clause that follows it, "XFOIL-class physics under-predicts this flap when tripped", does not
hold: the miss is an over-prediction (E11).

**The finding.** The 39 % shortfall is not a JXfoil defect and not a property of the 65(2)-415 data: it is what XFOIL's model does on
the NACA 66(mod)-312 tripped at the nose, compared with measurements on another section. JXfoil equals XFOIL to 1e-4 at every link.
Changing the section (with Re 3e6 -> 2.2e6) at the same 0.01 c trip moves the increment from 0.1446 to 0.2890 (+0.144), more than the
whole shortfall; the trip position matters by 0.002-0.003 only. Why the n66 loses so much (descriptive, `b5_boundary_layer.jl`,
`out/B5_boundary_layer.txt`, XFOIL boundary-layer dumps of the same sessions): tripped at 0.01 c, the n66's upper-surface turbulent
layer is already at incipient trailing-edge separation without the flap (trailing-edge H 3.2, the upper-surface C_f falling to about
1e-5); deflecting the flap separates it from x/c 0.95 (trailing-edge H 7.2 upper, 5.1 lower) and the summed trailing-edge
displacement thickness grows from 0.038 to 0.068 chord, which decambers the section. The 65(2)-415 tripped the same way stays attached
(H 2.0 -> 2.9; displacement thickness 0.025 -> 0.037). With free transition the n66 layer is laminar to x/c 0.77-0.79 and thin
(0.015 -> 0.017) and keeps 92 % of its inviscid increment. On the right section both codes **over**-predict TN 2149's increment:
rough 0.292 / 0.291 against 0.244 (+0.048, B4-F MISS by 0.008 beyond its band), smooth 0.348 / 0.349 against 0.316 (+0.032, HIT); and
the B6 panel study says refinement raises the increment further (0.300 at 320 panels). So a tripped XFOIL-class prediction of this
plain flap errs high by about 0.03-0.06 in increment, not low.

### B6, panel count (descriptive)
| quantity | 120 | 160 | 240 | 320 panels |
|---|---|---|---|---|
| NACA 0012 4 deg: dC_L, dC_D, dC_m vs 320 | -0.0000, -0.63 %, +0.0000 | +0.0002, -0.40 %, -0.0000 | +0.0001, -0.11 %, -0.0000 | C_L 0.4641, C_D 0.00829, C_m -0.0010 |
| NACA 0012 10 deg | +0.0007, -0.85 %, -0.0001 | +0.0006, -0.39 %, -0.0001 | -0.0000, +0.10 %, +0.0000 | C_L 1.1356, C_D 0.01160, C_m 0.0024 |
| 65(2)-415 rough flap increment at 0 deg | 0.2860 (FLAG) | 0.2918 | 0.2964 | 0.3001 |

The NACA 0012 coefficients are panel-converged at 160 panels well inside a quarter of the tolerances. The flap increment is not: it
grows by 0.0058, 0.0046 and 0.0037 per refinement and stands 0.0083 below the 320-panel value at 160 (flagged at 120 panels, against a
quarter of 0.04). By the registered consequence, the 160-panel increments of B4 and B5 carry a discretisation part of about -0.01
(possibly -0.02 extrapolated): refined, both codes over-predict the measured rough increment by more, not less. (The 160-panel value
here, 0.2918, differs by 0.0002 from the main run's 0.2920: `repanel_airfoil(af; npan=160)` then `repanel=false`, against the solver's
own repanelling.)

## 5. Group C: the CAD export round trip

OpenCascade was available (Gmsh 4.15.2 in the disposable environment `TEMP_DELETEABLE/gmsh_check`). Twelve files at chord 1000 mm
(`out/cad/`), read back and compared with their defining NURBS (`*.nurbs.json`) at 20,001 points per curve in each direction
(`out/C_roundtrip.txt`):

| section | file | deviation forward / reverse (mm) | structural checks | registered reading | amended pass (descriptive) |
|---|---|---|---|---|---|
| S1 NACA 4412, degree 4, 15 cp, closed edge | span 0 STEP, IGES | 5.6e-13 / 3.4e-13 | all pass | HIT, HIT | would read HIT |
| | span 500 STEP, IGES | 5.6e-13 / 3.4e-13 (both copies) | all pass | HIT, HIT | would read HIT |
| S2 NACA 65(2)-415, degree 5, 19 cp, edge open 0.004 c | span 0 STEP, IGES | not measured (no curve identified) | section curve not found by OCC length | MISS, MISS | 5.6e-13 / 2.3e-13 (STEP), 3.4e-13 (IGES); would read HIT |
| | span 500 STEP, IGES | not measured | same | MISS, MISS | 5.6e-13 / 2.3e-13, 3.4e-13; would read HIT |
| S3 optimiser k22_m015a iteration 30, degree 4, 14 cp | span 0 STEP, IGES | 5.6e-13 / 2.3e-13 | all pass | HIT, HIT | would read HIT |
| | span 500 STEP, IGES | 5.6e-13 / 2.3e-13 | face areas by OCC quadrature +0.38 % (limit 0.2 %) | MISS, MISS | areas from a 2 mm mesh within 0.0004 %; would read HIT |

**The CAD deviation: at most 5.6e-13 mm (5.6e-16 chord) on every curve of all twelve files, in both directions**, measured
(registered pass on 6 files, amended pass on the other 6): the exporter writes the defining curve exactly, to rounding in the last
printed digit, in STEP and in IGES, closed and open trailing edges, section and extrusion. The six registered MISSes are the check's
instrument (Section 6, D-4), not the export: OpenCascade's mass-property quadrature misreads the length of the degree-5 curve by
-0.137 % and the extruded face area of S3 by +0.38 %. The S2 open edge's base segment, the closed volumes of the STEP extrusions, the
IGES surfaces, the meshed volumes and the bounding boxes pass in every file. Descriptive, a property of the fits and not of the export:
S1 lies within 2.3e-4 chord of `naca4_airfoil(4412)`'s points and S2 within 8.7e-4 chord of the TN 2149 coordinates
(`out/C_export.txt`; 19 control points at degree 5 do not follow the tabulated nose circle closer); S3 is the optimiser's own curve
(app and optimiser evaluation identical, 0.0).

## 6. Defects found (evidence and proposed fixes; no source was changed)

**D-1, JXfoil `deflect_flap` (public source; real defect): a fold on the closing side.** On the 65(2)-415 at -5 deg (flap up, the
upper surface closes) JXfoil keeps a rotated node that lands forward of the hinge-line surface point, so the outline runs
x = 0.79877 -> 0.74806 -> 0.75000 -> 0.70124 along the upper surface (`sections/n652415_fm5.dat`: a Z-fold of 0.002 chord). XFOIL's
GDES FLAP trims the overlap and writes 0.79877 -> 0.77029 -> 0.75605 -> 0.73780 -> 0.70124 (`sections/n652415_fm5_xf.dat`). The fold
moves the inviscid C_L at 0 deg from 0.0243 (XFOIL's outline) to -0.2673 on JXfoil's (A4). The same happens, smaller, on the
NACA 0012 at +10 deg (lower surface closing: 0.74517 -> 0.75000 -> 0.74922 -> 0.75877, a fold of 8e-4 chord, against XFOIL's
0.74517 -> 0.74875 -> 0.75053 -> 0.75328 -> 0.75877): that is A4's other inviscid outlier (-8.0e-4). A scan of every JXfoil flapped
outline of this battery for x reversals near the hinge finds these two and no other; the +5 deg outlines used in B4 and B5 have none.
Proposed fix: on the closing side, intersect the rotated flap surface with the fixed surface (as XFOIL's FLAP does on its spline),
drop the fixed nodes aft of the intersection and the rotated nodes forward of it, insert the intersection point; add a guard that x
is monotone on each surface within a hinge neighbourhood, and tests against the GDES FLAP outlines of A4 including negative
deflections on cambered sections.

**D-2, JXfoil `deflect_flap(arc=:xfoil)` (public source; parity gap, not a fault of the flow):** the opening-side arc starts at the
surface point on the hinge line, XFOIL's at its own break points (the foot of the normal from the hinge, on its spline), so the outlines
differ by 1.9e-4 to 8.9e-4 chord over the arc (A4) and the inviscid C_L by up to 3.6e-4 where no fold adds to it (D-1). The
viscous cross-runs of B4 show the consequence at the flap increment: 0.0012-0.0014 between the two outlines, the same in either code
(the codes agree on a given outline to 1e-4). Proposed
fix: compute the opening-side breaks as XFOIL does if `arc=:xfoil` is to mean XFOIL's outline; otherwise rename the option.

**D-3, the private parity wrappers `validation/jxfoil_parity_20261207/xfoil_case.sh` (and the same awk in `xfoil_oper.sh` and
`xfoil_hinge.sh`): alpha <= -10 deg is misread.** The awk rule `/ a = /{a=$3; cl=$6}` does not match XFOIL's `a =-10.000` (no blank
after "=" for a seven-character number), so for every point at or below -10 deg the wrapper prints the previous point's alpha and C_L
with the new C_m and C_D. Evidence: `out/xf_selftest.txt` (the wrapper prints `a -9.000 CL -0.6296 Cm -0.1027 CD 0.01999` for the
-12 deg solution, whose C_L is -0.7925); in this battery's first XFOIL outputs the B4 sweeps showed -10..-12 deg as missing and a
corrupted -9 deg point, which produced a false B4-P MISS. No stored 7 Dec XFOIL record has a point at or below -9.5 deg (every
`*xf*.txt` of the parity folder checked), so the 7 Dec parity results are unaffected. Also: awk turns a NaN field into 0, so
non-converged NaN points print C_L 0 (flagged NOT CONVERGED, so harmless). Proposed fix: read the number after "a *=" (for example
`match($0, /a *= *-?[0-9]*\.[0-9]+/)`), likewise for CL, Cm and CD.

**D-4, the private CAD check `validation/ks_paper_20261114/stage21_design/nurbs_cad_check.jl` (and its extension `cad_roundtrip.jl`):
false structural failures from OpenCascade's mass properties.** The checks identify the section curve by its length from
`occ.getMass` and compare face areas from the same quadrature within 0.2 %. On the degree-5 S2 curve the quadrature gives 2043.689 mm
against the defining curve's 2046.4835 mm (-0.137 %), so no curve is identified and the deviation is not even measured; on the S3
extrusion it gives a face area 0.38 % high (1,020,986 against 1,017,146 mm2). The same OpenCascade curve sampled at 200,001 points
measures 2046.483495 mm, and a 2 mm surface mesh of the same faces gives the area within 0.0004 %. Proposed fix: identify curves by
end points and sampled length, and take lengths and areas from sampling or a fine surface mesh (or a tighter OCC tolerance where
exposed).

**D-5, the private test `validation/ks_paper_20261114/jxfoil_dual/test_inviscid.jl`: a reference that cannot fail usefully.** It
compares default-precision duals with default-precision central differences at h = 1e-3, which carry 2-5 % noise from the Float32
regions; a derivative error below that is invisible, and the test's own printout reads like a failure at the 1e-4 level. Proposed
fix: take the central differences in verification precision (the `_ptype` overload of `a3a_precision.jl`), where dual and difference
agree to 7 digits.

**Not defects, recorded:** XFOIL itself fails at 14.1-15.3 deg on the NACA 0012 at Re 6e6 (a NaN cascade in TRCHEK2; JXfoil converges
through to 18.2 deg, its maximum); JXfoil leaves 3 of 33 smooth-flap points (18-20 deg) as unverified branches. The flap increment is
not panel-converged at 160 panels (B6).

## 7. Deviations from the registration

- **D1 (before any model data on the section):** the TN 2149 lift reading uncertainty was widened from +-0.015 to +-0.02 where the four
  C_Q symbols overlap (the circle taken as the lowest symbol of a cluster; `data/tn2149_digitised.txt`). No band was changed.
- **D2 (before any battery run):** `n0012.dat` is XFOIL's NACA 0012 saved after `PPAR N 280` (280 nodes), not "SAVE before PANE":
  XFOIL's NACA command panels its buffer at once, so SAVE writes panel nodes; 280 of them give both codes a dense outline to repanel
  to 160.
- **D3 (written into the reader before its outputs were read):** the R margins for the two checks the registration's list does not
  name: slope 1 percentage point, C_Lmax 0.002 in C_L.
- **D4 (same):** B4-P is read by Section 0's parity rule on the flap-0 polars only (both codes on the same file); the flap-5 main runs
  are on different outlines and are compared through the cross-runs instead.
- **D5 (same):** B6's flag threshold "a quarter of the corresponding validation tolerance" is taken as a quarter of the per-point
  band: 0.0125 in C_L, 3.75 % in C_D, 0.0015 in C_m, 0.01 in the flap increment.
- **D6:** "one session from 0 up, one from 0 down" is applied from the run incidence nearest 0 where 0 is not in the list (Ladson's
  incidences); JXfoil's `sweep_anchor=0.0` does the same.
- **D7 (reader):** B2-F is read per row (six readings), each with its R and XFOIL's V.
- **D8 (after the first C run of 14:22 Madrid; written about 14:33, rerun 14:34-14:57):** a descriptive amended pass was added to
  `cad_roundtrip.jl` (curves identified by
  sampled length, face areas from a 2 mm surface mesh, the bounding box); its outcomes are reported as "would read", never as the
  registered reading. The registered pass was rerun with it and its result lines are identical to the first run's.
- **D9 (after the first reading; the wrapper's defect found about 14:45 Madrid):** the XFOIL output is read by `xf_runs.jl` in Julia
  (the wrapper's commands, the wrapper's rules, the alpha field corrected) instead of by the wrapper's awk, because of D-3. Every
  group B XFOIL session and A2 were rerun with it (the final rerun from 15:03:51 Madrid, after E10). Self-test against the wrapper:
  `out/xf_selftest.txt`. The first outputs are kept in the scratch folder (`TEMP_DELETEABLE/jxfoil_battery_20261211/xf_wrapper_first/`).
- **D10:** a point that XFOIL's session does not reach before the wrapper's 300 s limit (the NACA 0012 Re 6e6 sweep above 14 deg) is
  counted as a non-converged XFOIL point. Since the limit is wall-clock time, how far that one session gets depends on the machine's
  load (the wrapper run and the final rerun both reached 15.26 deg, with identical lines); no registered JXfoil reading depends on it.
- **D11:** the B5 chain runs XFOIL on JXfoil's flapped outline at every link (c4 and c6 as separate XFOIL cases on `n652415_f5.dat`),
  as B5-1 prescribes for c0, so that the chain separates solver from geometry throughout; B4's main XFOIL runs use XFOIL's own outline.

## 8. My own errors

- **E1:** I first wrote the registration's time as 13:40-14:20 Madrid; corrected to "finished 13:42" (the reading of the sources began
  about 13:27).
- **E2:** I first wrote the digitising time as 14:00-14:35; corrected to 13:44-13:54 (before any model run on the section).
- **E3:** the first `n0012.dat` held XFOIL's 160 panel nodes; redone with `PPAR N 280` before any battery run read it (D2).
- **E4:** the c_l axis calibration of TN 2149 Figure 14(b) was first misread; corrected in the data file before any model run on the
  section.
- **E5:** A3a's tolerance assumed that a default-precision central difference resolves 1e-4; it does not (Section 3). The MISS stands
  by the letter; the derivatives are right to 7 digits in verification precision.
- **E6:** for a moment I took another job's julia process for mine; identified by parent PID and start time; nothing was touched.
- **E7:** a few parse-check processes (seconds each) ran while two of my jobs were running, a brief third process against the
  two-process rule.
- **E8:** `xf_runs.jl` first formatted the Reynolds number as `2.2e+06`; changed to an integer before any XFOIL run.
- **E9:** I did not catch the wrapper's -10 deg defect (D-3) before the first reading; the false B4-P MISS was its symptom.
- **E10:** my first Julia reader for XFOIL (14:47 Madrid) collected the whole output in memory and read NaN fields as stale numbers
  instead of awk's 0; in the NACA 0012 Re 6e6 sweep (1.6 million NaN messages per failed point) it reached only 14.08 deg in its 300 s.
  I stopped it by its recorded PIDs at 14:54 (bash 6552, julia 6554 / Windows 35416; its XFOIL child had already ended). Its streaming
  successor (14:56) wrote all commands and closed XFOIL's input before reading the output; on Windows that close waits until XFOIL has
  read every command, and XFOIL stopped reading once its output pipe was full: a deadlock, seen as both processes idle after 7
  minutes. Stopped by its recorded PIDs at 15:03 (bash 7813, julia 7816 / Windows 17688; its XFOIL Windows 32456 had ended). The
  commands now go in from their own task (`xf_runs.jl`), and the final rerun started at 15:03:51. None of the two abandoned runs'
  outputs was read.
- **E11:** the reader printed B5-2's last rule as "XFOIL-class physics under-predicts this flap when tripped: true" although the miss is
  an over-prediction; the printout now states the sign (Section 4, B5).
- **E12:** `run_battery.jl` first compared whatever `out/readings.txt` was on disk, so a reader that crashed before writing it would
  have left the previous file to be compared. Found while testing the exit codes (about 15:22); the script now deletes the file before
  reading and fails with exit 2 if the reader writes none. Exit-code tests: plain `--read-only` exits 1 (the registered MISSes);
  `--read-only --against-reading` exits 0; with A1's recorded outcome changed to MISS in this file's block, it exits 1 and names the
  difference (the file was then restored from a copy and checked byte for byte).

## 9. Pictures

- `jxfoil_battery_naca0012.png`: (a) NACA 0012 lift at Re 6e6, Mach 0.15, tripped at 0.05 c, Ladson's three grits against JXfoil
  (solid) and XFOIL (dashed); (b) the drag polar. The two codes lie on top of each other up to 13.3 deg, XFOIL's last converged point.
  XFOIL fails from 14.08 deg (NaN cascade in its transition check) and its session reaches its time limit at 15.26 deg. JXfoil
  continues to its maximum at 18.2 deg.
- `jxfoil_battery_flap.png`: (a, b) the TN 2149 lift curves, rough and smooth, flap 0 and 5 deg. XFOIL is drawn wide and pale underneath,
  JXfoil thin on top, so both stay visible where they coincide (up to about 14 deg). (c) The B5 chain: the flap increment at 0 deg
  for c0..c6 in both codes, against TN 2149's rough increment (dotted; the grey B4-F band of +-0.04 spans the tripped 65(2)-415 links
  c3-c5) and smooth increment (dash-dot). The step that carries the shortfall is c0 to c3: a change of section at the same 0.01 c
  trip. The trip-position links (c0 to c1, c3 to c4 to c5) barely move. c2 shows that the n66 keeps its increment when its layer is
  laminar. All three tripped 65(2)-415 links sit just above the band.

## 10. The recorded reading (for `run_battery.jl --against-reading`)

**Reproduction by the entry script.** `julia --startup-file=no run_battery.jl --skip-tests --against-reading` ran from 15:23:03 to
16:10:24 Madrid with two processes at a time (log `out/full_run.log`; PIDs `out/PIDS.txt`). Every job exited 0, and the script exited
0: all 110 registered outcomes equal the block below. Against the outputs read above (kept in
`TEMP_DELETEABLE/jxfoil_battery_20261211/out_before_full/`):
- `out/readings.txt` is identical, values included. The 23 coordinate files regenerate byte for byte (`out/sections_regen.txt`).
- Every JXfoil result line (40 files), A2 in both codes, A4, the A3a and B5 diagnostics and the XFOIL reader's self-test are identical.
  A3 differs only in its timings.
- The XFOIL outputs are identical except the time-limited L6t session (D10): it reached one more point, 15.27 deg, printed as NOT
  CONVERGED where it had been MISSING. Both count as non-converged.
- The CAD round-trip result lines are identical (24). The STEP and IGES files differ only in the time stamp of their headers.

A1 (the package tests) was not rerun in this reproduction; its output `out/A1_runtests.txt` comes from the battery run.

```reading
A1 | JXfoil | HIT
A2-FT | JXfoil | HIT
A2-FT-ref | XFOIL | HIT
A2-Mach | JXfoil | HIT
A2-Mach-ref | XFOIL | HIT
A3a | JXfoil | MISS
A3b-4deg | JXfoil | HIT
A3b-10deg | JXfoil | HIT
A4 n0012 +5 | JXfoil | MISS
A4 n0012 -5 | JXfoil | MISS
A4 n0012 +10 | JXfoil | MISS
A4 n652415 +5 | JXfoil | MISS
A4 n652415 -5 | JXfoil | MISS
A4 n652415 +10 | JXfoil | MISS
A4 n66 +5 | JXfoil | MISS
A4 n66 -5 | JXfoil | MISS
A4 n66 +10 | JXfoil | MISS
B1-L V | JXfoil | MISS
B1-L R | JXfoil | HIT
B1-S V | JXfoil | MISS
B1-S R | JXfoil | HIT
B1-D V | JXfoil | HIT
B1-D R | JXfoil | HIT
B1-X V | JXfoil | HIT
B1-X R | JXfoil | HIT
B1-P | JXfoil | HIT
B2 IX 2.00e6-L V | JXfoil | MISS
B2 IX 2.00e6-L R | JXfoil | HIT
B2 IX 2.00e6-S V | JXfoil | MISS
B2 IX 2.00e6-S R | JXfoil | HIT
B2 IX 2.00e6-D V | JXfoil | HIT
B2 IX 2.00e6-D R | JXfoil | HIT
B2 IX 3.99e6-L V | JXfoil | MISS
B2 IX 3.99e6-L R | JXfoil | HIT
B2 IX 3.99e6-S V | JXfoil | MISS
B2 IX 3.99e6-S R | JXfoil | HIT
B2 IX 3.99e6-D V | JXfoil | HIT
B2 IX 3.99e6-D R | JXfoil | HIT
B2 I 2.00e6 free-L V | JXfoil | MISS
B2 I 2.00e6 free-L R | JXfoil | HIT
B2 I 2.00e6 free-S V | JXfoil | MISS
B2 I 2.00e6 free-S R | JXfoil | HIT
B2 I 2.00e6 free-D V | JXfoil | HIT
B2 I 2.00e6 free-D R | JXfoil | HIT
B2-F L4f -0.04 V | JXfoil | MISS
B2-F L4f -0.04 R | JXfoil | HIT
B2-F L4f 10.02 V | JXfoil | MISS
B2-F L4f 10.02 R | JXfoil | HIT
B2-F L6f 0.05 V | JXfoil | MISS
B2-F L6f 0.05 R | JXfoil | HIT
B2-F L6f 10.18 V | JXfoil | MISS
B2-F L6f 10.18 R | JXfoil | HIT
B2-F L9f -0.10 V | JXfoil | HIT
B2-F L9f -0.10 R | JXfoil | HIT
B2-F L9f 10.30 V | JXfoil | MISS
B2-F L9f 10.30 R | JXfoil | HIT
B2-P | JXfoil | HIT
B3 V | JXfoil | MISS
B3 R | JXfoil | HIT
B4-L rough0 V | JXfoil | MISS
B4-L rough0 R | JXfoil | HIT
B4-Z rough0 V | JXfoil | HIT
B4-Z rough0 R | JXfoil | HIT
B4-S rough0 V | JXfoil | MISS
B4-S rough0 R | JXfoil | HIT
B4-D rough0 V | JXfoil | MISS
B4-D rough0 R | JXfoil | HIT
B4-L rough5 V | JXfoil | MISS
B4-L rough5 R | JXfoil | HIT
B4-Z rough5 V | JXfoil | HIT
B4-Z rough5 R | JXfoil | HIT
B4-S rough5 V | JXfoil | HIT
B4-S rough5 R | JXfoil | HIT
B4-D rough5 V | JXfoil | MISS
B4-D rough5 R | JXfoil | HIT
B4-L smooth0 V | JXfoil | HIT
B4-L smooth0 R | JXfoil | HIT
B4-Z smooth0 V | JXfoil | HIT
B4-Z smooth0 R | JXfoil | HIT
B4-S smooth0 V | JXfoil | HIT
B4-S smooth0 R | JXfoil | HIT
B4-D smooth0 V | JXfoil | HIT
B4-D smooth0 R | JXfoil | HIT
B4-L smooth5 V | JXfoil | HIT
B4-L smooth5 R | JXfoil | HIT
B4-Z smooth5 V | JXfoil | HIT
B4-Z smooth5 R | JXfoil | HIT
B4-S smooth5 V | JXfoil | HIT
B4-S smooth5 R | JXfoil | HIT
B4-D smooth5 V | JXfoil | HIT
B4-D smooth5 R | JXfoil | HIT
B4-F rough V | JXfoil | MISS
B4-F rough R | JXfoil | HIT
B4-F smooth V | JXfoil | HIT
B4-F smooth R | JXfoil | HIT
B4-P (flap 0, same file) | JXfoil | HIT
B5-1 | JXfoil | YES
B5-1 reproduces A2 | JXfoil | HIT
C s1_span0.stp | export | HIT
C s1_span0.igs | export | HIT
C s1_span500.stp | export | HIT
C s1_span500.igs | export | HIT
C s2_span0.stp | export | MISS
C s2_span0.igs | export | MISS
C s2_span500.stp | export | MISS
C s2_span500.igs | export | MISS
C s3_span0.stp | export | HIT
C s3_span0.igs | export | HIT
C s3_span500.stp | export | MISS
C s3_span500.igs | export | MISS
```

## 11. Independent review (11 Dec 2026, 16:36 Madrid, added by the lead): STANDS WITH CORRECTIONS
`memory/project_docs/_records/2026-12-11_maturity/REVIEW_W110_JXFOIL.md`. All 110 letters stand; the registration preceded the first output by 5 s (file times only: commit or hash this record). Corrections that change what the letters may be taken to mean:
- **D-1 is wider:** with the default arc=:xfoil, `deflect_flap` folds the outline on the 65(2)-415 at every trailing-edge-up deflection from 3 to 15 deg, on the n66 at +6..+9 and -11..-15 deg, and on the NACA 0012 at ±9..±11 deg. arc=:inscribed never folded. The folded outline's inviscid C_L moves by 0.024 under a 5e-9 coordinate change. Cause: flap.jl lines 128-151, where the closing side is left uncut when no crossing is found near the hinge.
- **D-2 is understated:** in free transition away from alpha 0, the two codes' flap outlines differ by up to 0.012 in C_L and 9-10 % in C_D (transition moves 0.06 c). That, not the solver, causes the smooth flap-5 differences.
- **"JXfoil equals XFOIL"** holds for the solver on the same outline where both converge. B1-X compares JXfoil's maximum (18.2 deg, past the measured stall at 17.1-17.2) with XFOIL's last converged point (13.3 deg); at 18-19.3 deg JXfoil over-predicts lift by 0.56-0.75.
- **The smooth flap-increment HIT is fragile:** its 0.013 margin is smaller than the spread between two readings of the decisive data point. 0.670 (supported) gives HIT; 0.643 would give MISS.
- **S3's export is shifted** +10.217 mm in y from its JSON definition, with the chord inclined 0.585 deg. The shape is exact; which frame is the contract is to be decided.
- **D3** cannot be verified (the reader was edited after the first runs started), but it is not decisive. **A3b's thickness derivative** is 9-14 % from the extrapolated estimate: open. **B5:** Reynolds number alone moves the increment by at most 0.007; on XFOIL's outline the n66 increment is 0.147. The n66 increment itself is unvalidated (no data on that section). The Ladson file has 53 rows, not 51.

## 12. D-1 impact audit (lead, 17:21 Madrid, 11 Dec 2026)

The audit-and-fix agent rebuilt every recorded flap outline with its own construction and with the proposed `close=:intersect`
(`validation/jxfoil_flapfix_20261211/REPORT.md`). Two results of this battery are affected:
- **A4's two fold cases** (n0012 +10 deg, 65(2)-415 -5 deg): already recorded as D-1. With the intersecting cut, the inviscid ΔC_L
  against XFOIL's outline goes from -0.00073 to +0.00003, and from -0.316 to -0.0011.
- **B5 link c2** (n66, Re 3e6, free transition, flap +5 deg): the outline was uncut (a 1.0e-4 chord notch, no fold). The increment
  0.3538 becomes 0.3316 with the intersecting cut, and 0.3469 on XFOIL's own outline. The upper transition moves from 0.831 to 0.793
  (0.813 on XFOIL's outline). The "keeps its increment when laminar" share reads 0.87-0.91 instead of 0.92. The qualitative reading
  stands. Free-transition flap increments must be quoted with a spread of about 0.02 between outline constructions (0.332-0.354).
- Not affected: B4 (no letter can flip), the other B5 links, A2's G-A2b value, the KS stage-21 control-power readings (±30 deg cut
  correctly), and the cavitation port's flap (its own blended rotation).
The fix is under independent review (`validation/jxfoil_flapfix_20261211/REVIEW.md`); the default stays `close=:legacy`.
