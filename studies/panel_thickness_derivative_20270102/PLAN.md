# The panel method's derivative by thickness, with friction (plan item PAN-2)

Written 2027-01-02 05:07 Madrid time, before any run.

**Question.** `viscal_derivatives` gives exact derivatives of the viscous lift by shape and incidence. For the thickness direction the check of 11 December found 10 and 19 % difference from difference quotients, and called it undecided: the quotients at steps 0.02 and 0.01 differed from each other by 13 and 27 %. Is the derivative wrong, or the quotient?

**Method.** A copy of the package in which all single precision is double precision (scratch, `TEMP_DELETEABLE/pan_f64`, made by `twin.jl`), with the friction solve converged to 1e-10 instead of 1e-4. There, central differences of the full solve at relative thickness steps 1e-2, 3e-3, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, against the derivative from the same copy. Also the derivative of the package as delivered.

**Cases.** NACA 0012 at Reynolds number 6 million, 4 and 10 degrees (the December cases); NACA 4412 at 3 million, 2 and 8 degrees. Each with free transition and with strips at 0.1 on both sides. Default equations. Directions: thickness, and for comparison camber and incidence. Quantities: lift and moment.

**Rules**
- **D1** On the flat part of the step curve (three steps in a row whose quotients agree within 0.2 %), the derivative in the double-precision copy agrees with the quotient within **1 %**, lift and moment, in all eight thickness cases. Where the derivative is smaller than 0.02 per unit of relative thickness, within 2e-4 instead.
- **D2** The derivative of the package as delivered (single precision) agrees with that of the copy within **1 %**, same floor.
- **D3** No flat part: the case is reported as not decided, with the reason. A jump where transition passes a station is a reason only if it is shown.
- A case that misses D1 or D2: the cause is named and cured, or the guide says that this derivative must not be used.

**Expected:** D1 and D2 met; the quotients of December were noise and kinks.

**Then:** the thickness direction goes into the automatic test of the viscous derivatives.

---

## Second part, 09:14: points without a derivative. Written before any trial

**Fault.** `viscal_derivatives` first solves the point again, starting from the given answer. In some cases this second solve does not converge at all (`resolve_mismatch`, mismatch `Inf`) although the plain solve had converged, and the function returns nothing. Known: three of reviewer L's nine cases (NACA 23015 at -3 degrees, NACA 4418 with strips, NACA 0012 with a flap at 15 degrees), and since this morning NACA 0015, Re 3 million, free, lift 0.400 and 0.402 (0.398 and 0.390 are fine). The public design loop could not start because of it.

**Cure to be tried.** If neither restart from the answer converges to it, start from rest, as the plain solve does, without and with the transition check. Nothing changes where a restart works.

**Rule**
- **E1** In at least three of the five failing points the function now returns a derivative.
- **E2** Where it does, the derivatives of lift and moment by thickness, by a bump on the upper side and by incidence agree with the double-precision copy's within 1 % (floor 2e-4), or, if the copy gives none, with central differences of the copy on a flat part. A point that misses this must return nothing instead.
- **E3** Every point that had a derivative keeps it bit for bit (reviewer's other six cases).

### Note of 09:26: two of the eleven points were the wrong section

`rest.jl` builds NACA 0015 with the usual **open** edge (lift 0.451 at the angle used). The design loop failed on the same section with the edge **closed** (lift 0.400 and 0.402). So the two NACA 0015 lines of `rest_now.txt` and `rest_before.txt` are ordinary points, not the two failing ones of E1. `rest_closed.jl` runs the loop's own section at lifts 0.390 to 0.420 with the old version, the new one and the double-precision copy. The rules stay as they are; E1 counts the three cases of reviewer L and the two of this file, E2 and E3 hold for all lines of both files.

**E3, first file, read 09:26:** the seven points that had a derivative are the same in every printed digit; four points changed, all from nothing to a value.

### The wrong answer at lift 0.410 and its cause (09:58; `probe410.jl`, `scan410.jl`, `starts410.jl`)

The trial gave thickness slope +0.326 at lift 0.410 where differences give -0.031, so **E2 failed at this point**; the version before gave the same wrong numbers, so the fault is older than this morning.

- The lift itself is smooth there: `results/scan410.txt`, 41 points. Its slope jumps from -0.079 to -0.039 where the upper transition passes a panel point (at -0.0007 of the thickness parameter), and no piece has a slope near +0.33.
- `viscal_derivatives` solves again from the given answer. The first restart does not converge. The second does, 1.1e-4 from the given lift, far inside the limit of 2e-3, **but with the upper transition kept in station 42, where no transition takes place.** From rest the given answer comes back exactly, with the transition in station 43. (`results/starts410.txt`)
- **Cure:** a restart counts only if the transition of both sides lies inside the interval where the state has it; otherwise the next start is taken. The same check, and the one on the lift, are made once more after the steps on duals. If none passes, there is no derivative.
- **Rules:** E1 to E3 as written, all lines of `rest.jl` and `rest_closed.jl` again with this version ("cured"). Reference at lift 0.410: the differences of the double-precision copy at the smallest step (same stations), `results/rest_quot_closed.txt`. E3 for the points that had a derivative before, except lift 0.410, whose derivative was wrong.

### E1 to E3 with the cure, read 10:07 (`results/rest_cured.txt`, `results/rest_closed_cured.txt`)

- **E1 met:** all five points that had no derivative now have one (the three of reviewer L, closed NACA 0015 at lift 0.400 and 0.402); also lift 0.420.
- **E2 met at all points with a reference, lift 0.410 included now.** There, lift by thickness, bump and incidence: -0.0312498, +0.0386660, +0.0884585, differences -0.0312492, +0.0386663, +0.0884603; moment +0.0081968, -0.0052102, +0.0053385, differences +0.0081977, -0.0052103, +0.0053381.
- **E3 met:** the seven points of `rest.jl` and the two of `rest_closed.jl` (lift 0.390, 0.398) that had a right derivative keep every printed digit. Lift 0.410, whose derivative was wrong, changed.
- The double-precision copy itself gives no derivative at 0.410 and 0.420 (it has no start from rest), so its plain solutions and differences are the reference there.
- **How often the false restart happens is not known:** one of 17 points here. Designs of December that used these slopes near a change of transition station may have met it; the loop's own checks by the flow solver are not touched by it.
- **Next question** (`no_transition.jl`): does the plain solver itself return such states as converged answers?

**10:24. The plain solver does not return such states** (`results/no_transition.txt`): six sections (NACA 0012, 4415, 23015, 2412, 0015, hydrofoil C97), -2 to 12 degrees in steps of 0.25, single solves and polars, 684 answers, all converged, none without a transition. So the fault was in the derivative function's restart only, as far as this sample shows. Whole panel suite on the branch: 27 sets, 1,058 checks; commit ed6c0f7.

**13:52, correction after review Q (finding 2.2).** The heading at 10:24, "The plain solver does not return such states", is too wide. It holds for the 684 answers of that sample, no further: the reviewer found one, NACA 0015 with a closed edge at 7.00 degrees, Reynolds number 3 million. Its harm there is small, 6e-5 in lift.

**13:52, stricter check (findings 2.1 and 2.3).** A state that says "laminar to the edge" used to pass the transition check whatever its amplification; the reviewer planted 50 such states and none was seen. Now the amplification must allow it, and the station of transition must agree with the given answer's to one station. Rules K1 to K3 and their test: `review_q/check.jl`, result `review_q/check.txt`.

**14:03, the stricter check read (`review_q/check.txt`).** K1 met: 88 of the 88 points keep every printed digit. K2 met: 141 of 141 planted states refused. The comparison with the given answer's station does all the work; the condition on the amplification, written at the same time, refused none of them by itself (behind the true station the same array holds the shear stress, which is small), so it cannot fail here and is taken out again. K3 (the walk) follows.
**14:09, K3 met:** 44 points of the walk, none refused now, none before.
