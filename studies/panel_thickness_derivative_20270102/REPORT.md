# The panel method's derivative by thickness: reading (plan item PAN-2)

2 January 2027, 05:10 to 06:13 Madrid time, corrected after the independent review the same morning. Rules: [PLAN.md](PLAN.md). Review: [REVIEW_L.md](../reviews_20270101/REVIEW_L.md), "accept with changes"; the changes are listed at the end.

**Answer: the derivative was right, the difference quotients of December were not. But the delivered single precision lost up to 2.5 % of it in these eight cases, and up to 14 % in the reviewer's (NACA 2412, 3 degrees). That is cured: the derivative step now runs in double precision, and all 48 readings agree with the exact value to 0.01 % or within 2e-4.**

Change of lift with relative thickness, per unit:

| Case | Exact (copy in double precision) | Quotient against exact | Delivered before | Delivered now | Quotient at a step of 1 % |
|---|---|---|---|---|---|
| NACA 0012, 4 deg, free | +0.026162 | +0.0001 % | -1.7 % | +0.000 % | -7 % |
| NACA 0012, 4 deg, strips | +0.012854 | +0.0001 % | -0.3 % | -0.000 % | +24 % |
| NACA 0012, 10 deg, free | -0.111096 | +0.0000 % | -0.5 % | -0.000 % | +0.5 % |
| NACA 0012, 10 deg, strips | +0.019719 | +0.0002 % | +1.3 % | -0.000 % | +4 % |
| NACA 4412, 2 deg, free | +0.018127 | -0.0001 % | +2.5 % | +0.000 % | +5 % |
| NACA 4412, 2 deg, strips | -0.013137 | -0.0001 % | +0.3 % | +0.000 % | -3 % |
| NACA 4412, 8 deg, free | -0.057828 | -0.0000 % | +0.7 % | +0.001 % | +128 % |
| NACA 4412, 8 deg, strips | -0.054749 | -0.0003 % | +0.9 % | +0.001 % | +119 % |

**Rules**
- **D1 met** in all 16 thickness readings (lift and moment), and in all 32 for camber and incidence.
- **D2 missed by the package as delivered** in three of the eight lift readings (1.3, 1.7 and 2.5 %; the last from a derivative that the old package itself marked as not settled). Camber and incidence lost at most 0.06 % in lift. The moment by thickness lost up to 5.7 % and passes only through the rule's floor of 2e-4. **After the cure D2 is met everywhere.**
- **D3:** a flat part was found in every case.

**Causes**
- *December:* the steps were 2 and 1 % of the thickness. In such a step the transition point can pass stations of the boundary layer, and the lift has kinks there; the reviewer found this in four of the eight cases. In December's own case (NACA 0012, 4 degrees, free) no station moves: there the lift simply bends, its slope runs from +0.035 through +0.026 to +0.008 within 1.6 % of thickness. The quotient becomes steady only from steps of 0.3 % down to 0.001 %, depending on the case, and in single precision the rounding hides it there.
- *Single precision:* more thickness changes the flow on both sides, and the lift keeps only the small difference.

**The cure** (branch `panel-derivatives`, d00d6ec, not in `main`): `viscal_derivatives` starts from the same plain solution, bit for bit the one it had, and repeats its last step on double-precision numbers. It also settles faster: in 3 or 4 steps, where NACA 4412 at 2 degrees had not settled after 120. The step moves the values too, from the single-precision solution to the double-precision one: the lift returned with the derivatives differs from the plain solve's by up to 2.2e-4, the skin friction at the nose by up to 4 %. The transonic designer uses these derivatives for its stall and separation limits only when asked to (`clmaxgrad` and related keys; the default is differences). Its gradients change with the cure by up to 11 %, so earlier designs that used them carried an error of that size. What it did to them has not been looked at.

**Tests.** My first version (0b6b4cc) failed the panel suite: a test set defines its own method for the number type, and mine clashed with it. I first took the run as passed, because the exit code I read was that of the command behind the pipe. Cured in 9f78358 and d00d6ec. It also showed that this test set switches the package to double precision for the rest of the run, so all sets behind it had not tested the package as delivered. They now run before the switch; only the three sets that need double precision stand behind it. The sets passed in parts: the two halves on 9f78358, where two of the three sets behind the switch failed (12 and 6 checks), and those three again on d00d6ec. After the review the whole suite ran once more in one process, on 0f75b49, on 2 January 2027 (log written 08:25): all 26 sets that the three test files hold, 1,052 checks, none failed. The transonic design test passes (24 checks) but says nothing here, because it never calls the panel method; the reviewer ran the designer's own functions (`L/callers.jl`), and they work.

**Limits.** Two sections, four angles, all clear of the stall; the reviewer added nine cases on other sections. The derivative is local: it holds for a few tenths of a per cent of thickness, less where transition passes a station. A design step of 1 % can meet a third of the slope, or at NACA 4412, 8 degrees, the opposite sign. In three of the reviewer's nine cases, and with a control at -15 degrees, the function returns no derivative (`resolve_mismatch`), before and after the cure. With derivatives by incidence alone a part still runs in single precision (2e-5 of the derivative).

**Second part, 2 January (commit ed6c0f7).** The function first solves again from the given answer. Two faults were in that step.
- *No derivative.* At five points the restart did not find the answer again. It now also starts from rest, and all five have derivatives.
- *A wrong derivative.* At one of 17 points (NACA 0015 with a closed edge, lift 0.410) the restart settled with the upper transition in an interval where no transition takes place, 1.1e-4 away in lift. It gave +0.326 by thickness; differences in double precision give -0.03125. The older version did the same. Now a solution counts only if its transition lies where it says, and the function gives -0.03125.
- Points that had a right derivative keep every printed digit. Rules E1 to E3 in `PLAN.md`, all met; whole panel suite 27 sets, 1,058 checks. Reviewer Q is looking at it.
- How often such a false restart happens near a change of transition station is not known beyond these 17 points.

**Files.** `twin.jl` (the double-precision copy; `check.jl` used one made from the branch `review-panel-2`, ec664cf, whose other changes do not touch lift or moment; `friction.jl` one from 8b8047f), `check.jl`, `read.jl`, `results/` (`copy_*`, `delivered_*`: before; `cured_*`: after), `edit.jl` (the change). `idea.jl` is the trial before the change.
