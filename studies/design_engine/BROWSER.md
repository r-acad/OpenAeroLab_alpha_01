# Live interface checks · 22 December 2026 Madrid

The first test server took too long to open during Julia compilation. Its recorded PID was retired. After separating the solver from page startup the browser opened the local app. Port 8187 was a temporary test build, also retired by its recorded PID.

- Opened AC75, switched from P1 to P6 and confirmed that similar margins with different classifications produced a warning for P6.
- Opened Transonic and saw the hold on all 14 pairs. Removed the two unqualified points in a test selection. The remaining 12 reported worst CD 0.02875 stock and 0.01418 optimized. This narrower comparison does not clear the original range.
- Ran the default water study and selected the fastest point. The 38-knot row displayed CD 0.00738, minimum Cp −0.3094, nominal margin 0.2576 and shallow margin 0.2422. The corresponding plot and convergence record were present.
- In the final build on port 8186, selected low-speed air and saw the NACA 0012 reference errors of 3.5% mean and 8.6% maximum after display rounding. Switched to the natural-transition preset and confirmed speed units, lift and transition constraints. Returned to water.
- Set the thickness change to 4% and build variation to 1%. Launched the three designs across all 27 conditions. The browser returned three shortlisted choices. Worst drag values of 651.62, 645.37 and 658.21 N/m and shallow margins of 0.2403, 0.2508 and 0.2294 matched design1.out in baseline, thinner and thicker order. Selecting the thinner option showed 9.58% thickness and segmented STEP. Returning to the original showed 9.98%, original STEP and the approximate Lab fit warning.

STEP, JSON and DAT contents were exercised in Julia. No separate commercial CAD import or hardware test was performed.
