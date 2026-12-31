# Independent review of the water time-step control

**Accepted** for installation as an optional control. Source and existing evidence review only. The reviewer launched no jobs.

The staged Airfoil Lab form, case loading, submission and README agree with the existing Species C+H backend on a default of 0.99 and the inclusive range 0.5 to 1. The form shows and submits the value only for free-fluid water with a finite trailing edge. Imported sections may need a matching geometry preview before the form can determine the edge. This restriction applies to the new interface. Other backend callers retain their existing options.

The factor scales the initial proposal from the source, viscous and SST limits. The mixture limit, subsequent stage checks, retries and acceptance criteria remain intact.

In startup.out the 0.99 baseline took 60 accepted steps and 59 retries. At the same elapsed simulation time, 0.90 took 38 steps and 8 retries, and 0.75 took 42 steps and 4 retries. All three passed the recorded state, interface and balance checks. Both alternatives used 46 attempts. This supports offering 0.90 as a manual comparison when repeated retries occur. Keep the existing default. These counts describe one short, blunt-section startup at CFL 0.3. They establish neither runtime savings nor long-duration or physical accuracy for a design case.
