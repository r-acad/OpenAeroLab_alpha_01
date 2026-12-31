# Independent review: JXfoil `deflect_flap(close = :intersect)` (defect D-1), 11 Dec 2026

Reviewer: an independent review agent. Written at 18:50 Madrid. I checked the uncommitted worktree
`TEMP_DELETEABLE/worktrees/jxfoil_flapfix_20261211` (branch jxfoil-flap-fold from public main 5a48efd). I edited nothing there and
nothing in the public checkout, and I committed nothing. My scratch files are in `TEMP_DELETEABLE/review_flapfix_20261211/`
(scripts `rev_*.jl`, results in `out/`). All runs used one thread, and their PIDs are in `out/PIDS.txt`.

## Verdict: INSTALL AFTER CHANGES

The default is bitwise unchanged. The new cut is correct in every normal use, matches XFOIL, has exact derivatives and removes
the folds. One real defect needs a one-line fix first (F1), plus a test for it. The rest is small.

## Findings

| # | Severity | Where | Finding |
|---|---|---|---|
| F1 | Medium (fix before install) | `src/flap.jl` l.166 | With the hinge exactly on the closing surface (`yhinge = 0` with `delta > 0`, or `yhinge = 1` with `delta < 0`), `close = :intersect` throws "does not cross" in 68 of 600 cases (11 %). The only crossing is then the hinge itself (r = 0), where t = u. Rounding makes `i + t - (j + u)` = +3.6e-15, so the ordering test rejects it (NACA 0006 with 61 nodes, hinge 0.7, +5 deg). Legacy cuts all 600 at the hinge, which is XFOIL's answer (SSS returns S1 = S2 when the hinge is on the surface). The docstring promises an error only when no crossing exists. |
| F2 | Low | `src/flap.jl` l.164-169 | The search tests every segment pair, so its cost is O(m^2). Median times at +10 deg: 0.002 s at 161 nodes, 0.11 s at 1001, 0.73 s at 3001 and 3.4 s at 6001. Legacy takes 0.0001-0.002 s. That is harmless for the 161-node KS work, but slow for the 6000-node RANS foils if they ever switch to it. |
| F3 | Low | `src/flap.jl` l.173-175 | With `merge = 0`, a rotated node that lands within rounding of the corner leaves a 2e-17 segment. My constructed case: a flat lower surface with the flap point placed on a node, at 25 deg. Legacy does the same. The new code already drops exact coincidences (`<=`), which legacy does not. `merge = 0.1` removes the sliver. |
| F4 | Low (tests) | `test/flap_close.jl` | Two mutants survive the new test at 50/50: M2 removes the ordering test and M3 takes the first crossing instead of the nearest. So neither rule is pinned. In 1560 normal cases, no case had more than one accepted crossing, so the rules matter only for degenerate input. A test with the hinge on the closing surface would have caught F1. Also missing: a test of the no-crossing `ArgumentError`. |
| F5 | Low (docs) | `src/flap.jl` l.93 | The docstring says "xgdes.f, SSS". FLAP is in xgdes.f, but SSS is in xgeom.f (l.735). |
| F6 | Low (docs) | `src/flap.jl` l.94, `README.md` l.206 | "Surface nodes between the hinge line and the crossing stay fixed" holds only when the crossing lies aft of the hinge line. At large deflections it lies ahead of it, and those nodes are dropped. Example: NACA 6409, hinge 0.5, +45 deg, XFOIL's fixed break at x = 0.484. |
| F7 | Low (docs) | `src/flap.jl` l.81 | The `merge` paragraph says "`arc = :inscribed` only". In fact `merge` also acts on the closing-side crossing with `arc = :xfoil`. That was already true for the legacy `cut`, and it is true for `cut_whole`. |
| F8 | Info (docs) | `README.md` l.205-210, `test/flap_close.jl` l.97 | Not stated anywhere: (a) `:intersect` needs the hinge inside the section. With `yhinge` -0.3 or 1.3, it throws in 2 of 4 cases, while legacy returns some outline. Hinges at x 0.02-0.05 also throw. (b) With `arc = :inscribed` and `merge = 0.1`, legacy and intersect differ by up to 7.5e-5, because legacy drops a closing-side node near the tangent point. The test's "agree to rounding" holds for `merge = 0` only. (c) The run command in the test header (l.3) mixes the repository root and the package root. |
| F9 | Info (not caused by the patch) | - | Three older defects behave the same in both modes. (1) A plain airfoil with a dual deflection fails with `MethodError Float64(::Dual)`. (2) The opening side gets a 5.6e-17 segment when the hinge line falls within rounding of a node: 300 of 7840 cases, identical in both modes. (3) A hinge on the opening surface gives a zero-radius arc. |
| F10 | Info | author's scripts | The author's `madrid()` helper (`now() - 3428 s`) is wrong. The machine clock is Madrid time (Romance Standard Time; UTC 17:43 at 18:43). The "Madrid" stamps in REPORT.md and in `out/*.txt` are about 57 min early (for example, "17:25" was 18:22). |

## Required changes

1. F1: in `cut_whole`, accept `i + t <= j + u + 1e-9`. I tested this in a scratch copy. All 68 failures are gone. In all 600
   hinge-on-surface cases, the hinge becomes a closing-side node (to 8e-16) and nothing folds. The other 4132 outlines hash
   identically to the patch's.
2. Add tests: the hinge on the closing surface (both signs), and the no-crossing `ArgumentError`. For the latter, a 2-node flat lower
   surface at 178 deg throws as it should.
3. F5 and F6: correct the file name, and say which nodes stay fixed when the crossing lies ahead of the hinge line.

Recommended, not blocking: F7 (the `merge` text), F8 (a), state the hinge-inside requirement and the cost, and F2. For F2: rotation
about the hinge keeps distances, so a segment's distance from the hinge is the same for its rotated image. Skip pairs whose segments
are farther from the hinge than the best crossing so far; the answer stays the same. For F3, consider dropping a node within 1e-9 of
a segment length of the corner even when `merge = 0`. Neither change touches the default.

## Evidence (each item reproduced by me, not taken from the author)

1. **`cut_whole` against an independent construction.** I rebuilt every corner without the segment-pair search. Rays are cast from
   the hinge, r(theta) = r(theta + delta) is solved by scan and bisection, and the root nearest the hinge is kept.
   - Sample: 18480 outlines. 14 sections: NACA 0006 (61 and 161 nodes), 6409, 2415 (101), 0024, 23012, 4412 repanelled to 120, 2412
     with 2e-4 node noise, 4412 at 25 nodes, 0012 at 15 nodes, 2412 with a 1 % trailing-edge gap, the battery's 65(2)-415, n66 and
     280-node 0012. Hinges 0.02-0.98, deflections 0.01-60 deg in both signs, both arcs, y/t 0, 0.1, 0.5, 0.9 and 1.
   - For hinges 0.3-0.98 and y/t 0.1-0.9 (7840 cases), `:intersect` throws no errors. Its closing side has no x reversal, no proper
     self-crossing and no sliver.
   - In the same cases, legacy has 141 closing-side x reversals and 156 closing slivers. The closing side always holds the original
     nodes up to the corner, then rotated nodes (checked to 1e-13). The corner matches the reference to 4e-13.
   - The mismatches, errors and flags that remain come only from hinges in the nose (x 0.02-0.05, where my reference fails too) and
     from hinges on a surface (F1, F9).
   - Very small deflections (0.01-1 deg) and large ones (30-120 deg) work. The no-crossing error appears where it should: 170 deg on
     NACA 4412, and 178 deg on a flat 2-node surface.
   - A crossing exactly at a node gives no duplicate on the fixed side, but can leave a sliver on the flap side (F3).
   - Corner sweeps over 4000 deflections show no jump (largest |corner step| / |deflection step| = 0.024 chord per radian).
   - Script `rev_adversarial.jl`, output `out/adversarial.txt`. Classification in `rev_classify.jl` and `out/classify.txt`. Edge
     cases in `rev_edge.jl` and `out/edge.txt`.
2. **XFOIL 6.97 GDES FLAP on three sections the author did not use** (NACA 6409, 0006 and 2415 repanelled to 120; hinges 0.5 and
   0.9; ±1 to ±45 deg; 60 cases). The `:intersect` corner lies within 1.4e-6 to 1.5e-4 of XFOIL's printed fixed break. Legacy is off
   by up to 5.5e-3. The 1.5e-4 is the thin cambered 6409 at 1-3 deg, a shallow crossing on a polyline against XFOIL's spline.
   Script `rev_xfoil.jl`, output `out/xfoil.txt`.
3. **Default identity.** I took main's JXfoil by `git archive 5a48efd` and ran my own sample of 3040 outlines on it and on the patched
   copy. The sample: 10 sections, 30 pseudo-random hinges (0.35-0.95) and deflections (±45) per section, plus ±0.001 to ±0.7 deg;
   both arcs; `merge` 0, 0.05 and 0.2; `yhinge` 0.25 and 0.8; `narc` 5; and 160 dual outlines with 3 partials each.
   - The two output files are byte-identical (sha256 2d92f3c0...7a2b2c, 7297161 bytes).
   - An explicit `close = :legacy` equals the default in all 3040 cases, partials included.
   - Script `rev_bitwise.jl`, outputs `out/bitwise_*.bin`.
4. **Dual numbers.** I used 12 cases of my own and 4 directions: a y bump, an x stretch, the deflection, and the hinge x (a dual
   hinge works).
   - The dual values equal the plain outline bit for bit in every case.
   - The largest |dual - central difference| over the whole outline is 3.2e-9 at h = 1e-6, and 3.6e-8 at h = 1e-7. The 0.1 deg
     case is the worst, as expected for a shallow crossing.
   - The search reads the primal of the very values the dual path computes. So the plain search and the dual evaluation always use
     the same segment pair, and they cannot pick different crossings.
   - Next to a node, the node count changes at the switch. The corner itself moves continuously (item 1).
   - Script `rev_dual.jl`, output `out/dual.txt`.
5. **Tests.**
   - The worktree's full suite (`julia --project=<worktree>/third_party/JXfoil test/runtests.jl`, 18:22-18:33 Madrid) passed: 19
     testsets, 477 passes, 0 fail, exit 0. The new testset passed 50/50. Log: `out/runtests_worktree.txt`.
   - Deliberate breaks, made in scratch copies only:
     - M1, the legacy `cut` in place of `cut_whole`: 7 failures, at l.57 (the 65(2)-415 fold), l.68 (the fold sweep), l.83 (the
       corner property, 3 cases) and l.90 (XFOIL's corners, 2 cases).
     - M4, the reversed ordering: 2 errors.
     - M2 and M3 survive (F4).
   - Output `out/mutants.txt`.
6. **Audit claims.**
   - (a) **KS stage 21 is not affected: confirmed.** I used `t78_read` seed, base and ctrl and `t83_read` base, at ±30 deg, hinge
     0.70, default arc. Legacy and intersect give the same node counts, and their nodes differ by 0 to 3.5e-18. The legacy cut
     already finds the crossing from 8-16 deg on these outlines, so ±30 deg has a margin of at least 14 deg. Script `rev_ks21.jl`.
   - (b) **B5 c2: reproduced exactly** in 1.5 min.
     - The stored `n66_f5.dat` equals the default outline to 4.9e-9 (8-decimal rounding). Its notch is 1.0e-4.
     - Flap 0 gives C_L 0.25592.
     - The default outline gives an increment of 0.35382 (upper transition 0.8307). The intersect outline written with 8 decimals
       gives 0.33163 (0.7934). XFOIL's outline gives 0.34693.
     - Side note: rounding the outline to 8 decimals alone moves the increment by 2e-4 (default) to 8e-4 (intersect). That is far
       below the 0.022 change, which is therefore real.
     - Script `rev_b5c2.jl`, output `out/b5c2.txt`.
7. **Docs.** The README's examples are right. Legacy folds at ±9..±11 deg on the 280-node NACA 0012 and at -3..-24 deg on the
   65(2)-415 (hinge 0.75). The inviscid C_L at 0 deg and Mach 0 is -0.2916 on the folded outline, against 0.0243 on XFOIL's. The
   rest of the README and docstring is accurate, apart from F5-F8.

The scratch folder can be deleted. Move the `rev_*.jl` scripts out of it first if they should be kept.

## Lead's note on F10 (11 Dec 2026, 17:49 Madrid)

F10 is wrong. At 17:48 Madrid the machine showed 18:45:06 local and 17:45:06 UTC, while the web Date headers of two sites read
16:48:00 and 16:48:01 GMT. The machine clock runs 57 min fast, as recorded in the cavitation ledger's clock note of 10 Dec, and
Madrid time = machine time - 3428 s. The author's `madrid()` stamps are correct. The other findings stand; F1-F8 were sent back to
the author at 17:49 Madrid.

## Round 2: confirmation review of the author's second round (11 Dec 2026, 18:40 Madrid)

Reviewer: the same independent review agent. I checked the worktree's diff, which equals the refreshed `flapfix.patch` (+257/-9,
sha256 5b806304...45897). I edited nothing in the worktree or the public checkout (still 5a48efd) and committed nothing. My scratch
files are in `TEMP_DELETEABLE/review_flapfix_20261211/r2/` (scripts `rev_r2_*.jl`, results in `out/`). All runs used one thread, and
their PIDs are in `r2/out/PIDS.txt`. Times are Madrid = machine clock - 3428 s.

**F10 is withdrawn.** I accept the lead's clock note. My check compared the machine's own zone with its own UTC, so it could not see a
fast clock. The author's `madrid()` stamps are correct.

### Verdict: INSTALL

The default is still bitwise unchanged. F1 and F2 are fixed correctly. F4-F8 are done. The new tests catch the mutants. My new
remarks below are all Info and need no change before installing.

### Round-1 findings

| # | Status |
|---|---|
| F1 | Fixed (`src/flap.jl` l.191, reasoning at l.170-173). Verified below. |
| F2 | Fixed, with a search pruned by distance from the hinge (l.178-189). Exact; verified below. |
| F3 | Unchanged. It is optional, behaves like legacy, and `merge` is the documented remedy. |
| F4 | Fixed (`test/flap_close.jl` l.125-175). My premise was wrong. Second crossings near the nose are common at small deflections: my sample here has 2495 cases with 2-12 accepted crossings, and the author's census has 194. Both rules now have tests. |
| F5-F8 | Fixed in the docstring (l.81-104) and the README (l.206). |
| F9 | Older defects, unchanged and out of scope. |

### The five checks

1. **The F2 pruning cannot drop the true nearest crossing.**
   - The argument holds. Rotation about the hinge keeps distances, so a segment and its image share one range of distances from the
     hinge.
   - A crossing lies in both ranges. So a pair whose ranges are more than 1e-9 apart cannot cross.
   - A crossing's distance is at least the larger of its two lower bounds. So a pruned pair can never satisfy `r < best`.
   - The pairs that are tested, their order and every update of `best` are therefore those of the full search. The dual path prunes on
     primal values only, so it chooses the same pair.
   - Test: I removed the pruning line in a scratch copy and compared both versions on 25,886 outlines, one hash each. The sample:
     23 sections, among them three wavy or heavily noisy ones, and NACA 4412 scaled by 1e-3, 1e3, 1e6 and 1e8 or shifted by x + 1e4.
     Hinges 0.05-0.97; deflections 0.001-45 deg in both signs; both arcs; y/t 0.5, 0.1, 0.9, 1e-9, 1e-6 and on the surface. Also
     120 dual outlines (values and 3 partials) and 6 outlines of a 3001-node section.
   - All 25,886 lines are identical, including the 2495 cases with 2-12 accepted crossings. The pruned search takes 0.016-0.020 s at
     6001 nodes.
2. **The F1 tolerance cannot admit a wrong crossing with the hinge inside.**
   - I removed the tolerance in a scratch copy and compared on the same 25,886 cases. No outline changes.
   - The only differences are 447 cases where the version without the tolerance throws and the patch returns an outline. 434 of them
     have the hinge on the surface (y/t 0 or 1).
   - The other 13 have the hinge strictly inside (y/t 1e-9 and 1e-6), all on the section shifted by x + 1e4, where coordinate rounding
     is about 2e-12. With the hinge 1e-11 to 1e-8 from the surface, the corner lies 1e-11 to 8e-9 from the hinge. That is the crossing
     next to the hinge, within the conditioning of a crossing at 0.001 deg, not a wrong one.
   - This agrees with the bound at l.172-173. A crossing admitted only by the tolerance lies within 1e-9 L / (2 sin(|d|/2)) of the
     hinge.
3. **Mutants.** I rebuilt two mutants myself.
   - M3 (the first crossing instead of the nearest) fails 4 tests at l.172.
   - M5 (no tolerance) fails 4 tests at l.148.
   - The author's logs for M1-M5 agree with this.
   - Full worktree suite (18:26-18:36): 20 testsets, 513 passes, 0 fail, exit 0. The new testset passed 36/36.
4. **Default bitwise.** My round-1 sample (3040 outlines, 160 of them dual) on the round-2 code gives a file byte-identical to main's
   (sha256 2d92f3c0...7a2b2c). An explicit `close = :legacy` equals the default in all 3040.
5. **Docs.** They are correct.
   - The `merge` paragraph and the file names (FLAP in xgdes.f, SSS in xgeom.f) are right now.
   - The nodes kept or dropped on either side of the hinge line are described correctly.
   - The hinge-inside requirement is stated.
   - With `merge = 0`, inscribed legacy equals intersect to 1.6e-15 on 13 sections.
   - The `merge = 0.1` figures hold as geometric distances on my sections: at most 6.0e-5 at 100-280 nodes, 1.5e-4 on the 57-node
     table and 8.1e-4 on the 17-node outline.
   - The cost (about 0.02 s at 6000 nodes) and the test header's run command are right.

### New remarks (Info, no change needed)

- **R2-1** (`src/flap.jl` l.97-100, `README.md` l.206). The nose limit "hinge x below about 0.05" depends on thickness. NACA 0018 and
  0024 also fail at x = 0.10 (52 cases, all on those two sections).
- **R2-2** (l.99-100, l.173, README l.206). "Beyond the closing surface it throws" has a rounding band. With the hinge about 1e-8
  outside at 0.1 deg, 12 of 3276 such cases return a cut at the hinge instead. That is the answer for a hinge on the surface, so it is
  harmless. The words "the hinge is on the surface" at l.173 mean "within that bound of it".
- **R2-3** (l.103, README l.206). The `merge = 0.1` figures are geometric distances. Node for node, the outlines differ by up to 4e-4
  (101 nodes), because with equal node counts the two modes can drop different nodes. "The outlines lie within ... of each other"
  would say this exactly.
- **R2-4** (l.178-191). The pruning slack and the ordering tolerance are absolute (1e-9), sized for coordinates in chords. The answer
  was still exact at a scale of 1e8 in my sample, so no action is needed.

The `r2/` scratch folder can be deleted. Move the `rev_r2_*.jl` scripts out of it first if they should be kept.
