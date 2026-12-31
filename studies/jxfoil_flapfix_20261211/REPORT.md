# JXfoil flap fold (D-1): impact audit and fix (11 Dec 2026)

Written by the audit-and-fix agent; saved by the lead at 17:25 Madrid (the harness blocked the agent from writing report files).
Nothing committed or pushed. The main checkout is untouched. Times are Madrid.

## Summary

The audit found two affected results:
- **A4's two fold cases** (W1.10 battery), already recorded as D-1.
- **B5 link c2**, a free-transition flap increment that moves by -0.022.

All the KS stage-21 control-power readings are not affected: at ±30 deg the old cut already finds the right corner.

## 1. Audit (D-1, `arc=:xfoil` default)

Every recorded outline was rebuilt with the construction it used and with `close=:intersect`. Each was checked for x reversal near the
hinge, self-intersection, duplicate nodes and an uncut closing side (scripts `audit.jl`, `audit_free.jl`, `audit_extra.jl`). No design runs.

Why ±30 deg escapes: with `arc=:xfoil` the crossing lies ahead of the hinge line only when tan(|δ|/2) is larger than the slope of the
closing surface. That always holds at 30 deg (tan 15 deg = 0.27). At 3-20 deg it usually fails, and the closing side is left uncut in
132-218 of 360 outlines per section.

| # | Result (where recorded) | Outline | Finding | Class |
|---|---|---|---|---|
| 1 | KS stage-21 control power, every stored iterate of t78base (43), t78ctrl (26), t83base/ctrl, t83cbase/cctrl, t83rbase_m050-m083, t83rctrl_m050/065/073, t83pctrl_m050-m083 (`jx_separation.jl`, `JXFLAP_ARC` unset) | ±30 deg at 0.70, 161 nodes | 470 outlines: 0 folds, 0 uncut; legacy and intersect agree to ≤5.4e-17 | NOT AFFECTED |
| 2 | Final reads t78_read (seed/base/ctrl) and t83_read (base): +2.1046 / -2.1000 and targets, rule references, t83rbase +1.59637 / -2.11017 | same | identical (≤3.5e-18) | NOT AFFECTED |
| 3 | tmbase_*, tmctrl_*, rcl_1, rcl_jt (`JXFLAP_ARC=inscribed`; rcl6/rcl7 with `JXFLAP_MERGE`) | inscribed | D-1 cannot occur; 0 folds, 0 duplicate nodes | NOT AFFECTED |
| 4 | Seed control power `fp_*.txt` (`flap_polars.jl`), `flap_geom.jl` | NACA 0012/0018, ±30 deg at 0.70 | identical | NOT AFFECTED |
| 5 | `diag_fl.jl`, `diag_fl2.jl`, `diag_fl3.jl` | 577-node mesh outline, ±30 deg | identical | NOT AFFECTED |
| 6 | KS flap RANS foils (`make_flapped.jl`, ledger 117) | inscribed, narc 40, fillet | 8 foils (6019-6029 nodes): no reversal, crossing or duplicate | NOT AFFECTED |
| 7 | Hinge-moment parity (`n12f10`, `n12fm10`) and the package hinge test | ±10 deg at 0.75 | no fold, but uncut: 8.4e-5 chord notch; both codes ran on the same file, so parity holds | NOT AFFECTED (parity) |
| 8 | W1.10 A4: n0012 +10 and 65(2)-415 -5 | stored files | fold (known D-1). Inviscid ΔC_L against XFOIL's outline: -0.00073 -> +0.00003 and -0.316 -> -0.0011 with intersect | AFFECTED (known, recorded) |
| 9 | A4, the other seven cases | stored files | uncut, notch 6e-6 to 3.1e-4 chord; A4 still misses on outline distance because of the opening side (D-2) | NOT AFFECTED |
| 10 | B4 rough/smooth flap increments at α=0 (B4-F) | 65(2)-415, +5 deg | Δ = +0.00001 / +0.00004 | NOT AFFECTED |
| 11 | B4 smooth flap-5 polar (B4-L/Z/S/D smooth5) | as 10 | recomputed -6..10 deg; default reproduces the stored T5s exactly. Intersect: max abs ΔC_L 0.0023 (at 3 deg), abs ΔC_D / C_D ≤ 1.19 %. Worst case L RMS 0.0365/0.04, max 0.0565/0.07; Z ±0.02 deg; S ≤1.9 %/7 %; D ≤8.3/10.3 % against 15/25 %. No letter can flip | NOT AFFECTED |
| 12 | B5-1, c0 (= A2 G-A2b 0.14458), c1, c3, c4, c5, c6 | n66 / 65(2)-415, +5 deg | Δ ≤ 8e-5 | NOT AFFECTED |
| 13 | **B5 c2**: n66, Re 3e6, free transition, increment 0.3538 (READING B5-2 table and figure c, descriptive) | n66 +5 deg, uncut, notch 1.0e-4 | intersect 0.3316 (-0.0222); on XFOIL's outline 0.3469. Upper transition 0.831 -> 0.793 (0.813 on XFOIL's outline). The "keeps its increment when laminar" share reads 0.87-0.91 instead of 0.92 | **AFFECTED** (the number; the qualitative reading stands) |
| 14 | flap3_20261210 (A2 third opinion; KS runs used `n66_flap5c.dat`) | n66 +5 deg | no fold; 1.0e-4 chord from the intersect cut on a fully turbulent surface; inviscid increment 0.37726 vs 0.37734 | NOT AFFECTED |
| 15 | Cavitation port flap (`cav_opt_cav.jl` ~l.77, `cav_opt_cav_next.jl`) | its own blended rotation, not `deflect_flap` | monotone at ±5 and ±10 deg, blend 0.05, on the wall and on a dense resample. Blend 0 would fold, but no recorded run used it | NOT AFFECTED |
| 16 | jxfoil_dual probes, parity-stage test logs | - | diagnostics only; no aerodynamic number quoted from them | NOT AFFECTED |

No result is CANNOT TELL. `JXFLAP_MERGE` does not cure D-1: merge only acts once a crossing has been found.

## 2. The fix

- Worktree `TEMP_DELETEABLE/worktrees/jxfoil_flapfix_20261211`, branch `jxfoil-flap-fold` from public main 5a48efd, uncommitted; the new
  test file marked intent-to-add in the worktree only. Patch: `flapfix.patch` here (reverses cleanly in the worktree).
- 4 files under `third_party/JXfoil`, 173 insertions and 5 deletions.
- `src/flap.jl`: l.74-99 docstring and the new keyword `close::Symbol = :legacy`; l.103 an `ArgumentError` for any other value than
  `:legacy` or `:intersect`; l.155-177 new `cut_whole(xs, ys)`, like XFOIL's FLAP: it intersects the whole closing surface with its image
  rotated about the hinge; each crossing joins two surface points equally far from the hinge that subtend the deflection; it keeps the
  crossing whose fixed point lies ahead of the flap point (i+t ≤ j+u) and nearest the hinge; the search uses plain values, the point is
  computed in the dual type; nodes on the crossing are dropped (also within `merge` when `merge > 0`); an `ArgumentError` if there is no
  crossing. l.185 and l.188: `close === :intersect ? cut_whole(...) : cut(...)`.
- `test/flap_close.jl` (new, 120 lines), included from `test/runtests.jl`. `README.md`: the `close` section; the old sentence "cut where
  they cross" replaced.

## 3. Tests

- New testset 50/50: the legacy fold kept on the 65(2)-415 at -5 deg with intersect clean there; a sweep of NACA 0012, 4412, 65(2)-415
  over both arcs, hinges 0.60-0.85, -30..30 deg (2160 outlines): no fold, crossing or duplicate; the corner property to 1e-12; six of
  XFOIL's printed breaks within 3e-5; mirror symmetry and inscribed legacy = intersect to 1e-12; dual derivatives against central
  differences within 2e-6.
- Full JXfoil suite in the worktree: 477 pass, 0 fail (17:14:47).
- Fold sweep (7 sections × hinges 0.60-0.85 × -30..30 deg × both arcs, 5040 outlines per mode): legacy `arc=:xfoil` folds 399, intersect 0.
  The 30 inscribed "folds" are a separate older defect (N-1) and appear identically in both modes.
- Native XFOIL FLAP comparison (180 cases: 5 sections × hinges 0.70/0.75/0.80 × ±3..30 deg):

| Section | Closing-side distance, intersect | legacy | Max abs ΔC_L inviscid, intersect | Folds, legacy |
|---|---|---|---|---|
| n0012 (280-node file) | 1.6e-6 | 5.0e-4 | 0.00024 | 5 |
| 65(2)-415 | 1.2e-4 | 5.2e-3 | 0.0025 | 15 (ΔC_L up to 12.4) |
| n66 | 3.0e-5 | 2.0e-3 | 0.00078 | 8 |
| NACA 0012 | 5.6e-6 | 1.3e-4 | 0.00016 | 0 |
| NACA 4412 | 4.7e-5 | 3.3e-4 | 0.00029 | 0 |

  With intersect, the remaining whole-outline distance (up to 1.8e-3) and ΔC_L come from the opening side (D-2). XFOIL's outlines never fold.
- Dual derivatives (112 cases): dual values bitwise equal to the plain outline; largest abs(dual - FD) 1.5e-10 at h=1e-6, 1.5e-9 at h=1e-7.

## 4. Default bitwise unchanged

11262 records as raw bits (11088 plain outlines: 7 sections × hinges 0.60-0.85 × deflections -30..30 plus ±0.5, ±2.5, ±7.3 × both arcs ×
both closing sides × merge 0 and 0.1; 6 hinge-height cases; 168 dual outlines with three partials each). Main and the final worktree code
give byte-identical files (33,775,434 bytes, sha256 84834a25…dd33be). An explicit `close=:legacy` equals the default in all 11088 plain
cases. Rerun on the final `flap.jl` after the last docstring edit. Bitwise record files (about 100 MB):
`TEMP_DELETEABLE/jxfoil_flapfix_20261211/bitwise/`.

## 5. Open items

1. Adoption: the default stays `:legacy`. Switching changes nothing in the KS readings; it changes A4's two fold cases and B5 c2. A
   `JXFLAP_CLOSE` key in `jx_separation.jl` and in the battery's `sections.jl` would be the switch.
2. N-1, a separate older defect: with the inscribed arc, a duplicate node appears when the tangent point lands on a polyline vertex (n66,
   hinge 0.80, every trailing-edge-up deflection); independent of `close`; `merge=0.1` removes it.
3. D-2 untouched: the opening side differs from XFOIL's (up to 1.8e-3 chord), which is why A4 keeps missing on outline distance.
4. B5 c2 spread: free-transition flap increments vary by about 0.02 between outline constructions (0.332-0.354); quote them with that spread.
5. Polyline, not spline: the new cut works on the polyline; XFOIL cuts its spline and adds break points near the corner (up to 1.2e-4
   chord on the 26-point table section).
6. `parsecheck.jl` misses lowering errors: a misplaced `;` passed it and failed only at load. The agent added a `Meta.lower` pass for its
   new scripts.

## Paths

- This folder: `flapfix.patch`; scripts `common.jl`, `audit.jl`, `audit_free.jl`, `audit_extra.jl`, `fold_sweep.jl`, `xfoil_compare.jl`
  (XFOIL runs in `xf/`), `dual_check.jl`, `bitwise_default.jl`, `bitwise_compare.jl`; `out/` (audit, fold sweep, XFOIL comparison, dual
  check, runtests, bitwise comparison, PIDS).
- Worktree: `TEMP_DELETEABLE/worktrees/jxfoil_flapfix_20261211`.
