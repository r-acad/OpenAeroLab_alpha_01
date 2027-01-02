# Studies

The working records behind the solvers: what was asked, the rule set before a run, what came out, and the scripts that did it. They were written while the work went on, so they hold wrong turns as well as results. The newest entries are usually at the end of a file, and a later entry overrules an earlier one.

What is not here: raw result tables, frozen copies of the solvers, measured data and scans that belong to others, and the work for papers that are not published yet. A script may therefore name a file that is missing. In the records of 2027 `PRIV` is the private development folder, `T` or `TEMP_DELETEABLE` its scratch folder, `PUB` this repository and `RV` the folder of reviews (here `reviews_20270101`). `<workspace>` stands for the folder that holds this repository and the private development folder.

GitHub's ZIP download leaves this folder out, because the app does not need it. A clone has it.

| Folder | The question | Read first |
|---|---|---|
| **Hydrofoil** | | |
| `ac75_angle_20261226` | How large a change of angle can the hydrofoil section stand without cavitation? Led to section C and its thinner successor (`../designs/hydrofoil_C97`) | `STUDY_LOG.md` |
| `ac75_third_opinion` | What does a third solver say about the hydrofoil section? | `READING.md` |
| `hydrofoil_wall_order_20270102` | Why is the hydrofoil solver's density at a wall not second order? | `PLAN.md` |
| `cavity_test_20270102` | A small settled cavity for the automatic tests | `PLAN.md` |
| **Controls, flaps and stall** | | |
| `high_lift_20261228` | Largest lift with a control turned, then with slats and slotted flaps | `PLAN.md` |
| `stall_test_set_20261227` | How good is the largest lift of the low-speed solver on six sections? | `PLAN.md` |
| `stall_correction_20261227` | Does the separation correction of Griffin et al. (2026) repair it? | `PLAN.md` |
| `drag_deficit_20261228` | Why is the computed drag near the stall below the tunnel's? | `PLAN.md` |
| `high_lift_drag`, `coupled_controls` | Drag of a NACA 0012 at high lift, and a cheaper setting for the fine mesh | `READING.md` |
| `nose_transition` | Why was the drag too high near the stall? | `STUDY_LOG.md` |
| **Eddies instead of a model** | | |
| `lbm_box_20261228` | A wall for a lattice-Boltzmann box that works at any angle | `PLAN.md` |
| `lbm_hump_20261229` | The same box on NASA's hump, where the flow separates (the length is met, the profiles are not) | `PLAN.md` |
| `lbm_section_20261231` | The same box on the rear of a stalled wing section: not passed, and why | `REPORT.md` |
| **The low-speed solver** | | |
| `steady_solver` | From a march in time to a steady solver | `STUDY_LOG.md` |
| `polar_sweep`, `gpu_start`, `scaling_solver` | Faster sweeps, faster start on the card, larger meshes | `STUDY_LOG.md` |
| `lowspeed_mesh_20261225`, `thick_base` | A wall on the section's true curve; thick rear edges | `STUDY_LOG.md` |
| `transition_search_20261227` | How to move the transition point without breaking the flow | `PLAN.md` |
| `implicit_benchmark_20261113` | The first implicit airfoil solvers, compared | `README.md` |
| `mesh_family_20270101` | How much of the lift and drag on the Fine mesh belongs to the mesh? Another set of cell rows was tried and not taken | `PLAN.md` |
| `wall_omega_20270101` | Why is the computed friction 1.5 to 9 % too low, and what cures it (an option, off) | `PLAN.md` |
| `wall_nodes_20270102` | Do the wall points of the meshes lie on the section's curve? | `REPORT.md` |
| **The transonic solver** | | |
| `transonic_family_20270102` | RAE 2822, Case 9 on a true family of meshes | `PLAN.md` |
| **The panel method JXfoil** | | |
| `panel_count_20270102` | How many panels are enough? Led to a fault at closed trailing edges | `PLAN.md` |
| `panel_thickness_derivative_20270102` | Why was the derivative by thickness with friction 10 to 19 % off? | `REPORT.md` |
| `jxfoil_parity_20261207` | What only XFOIL could do | `README.md` |
| `jxfoil_battery_20261211`, `jxfoil_flapfix_20261211`, `jxfoil_wake_check_20261225` | A battery of checks and two faults it led to | `READING.md`, `REPORT.md` |
| `nfoil_review_20261228` | What NFoil can teach our solvers | `PLAN.md` |
| **The lattice solvers** | | |
| `octree_repairs_20270102`, `turbulence_box_repairs_20270102` | Repairs after two independent reviews, each with its rule and planted faults | `PLAN.md` |
| **Across the solvers** | | |
| `reviews_20270101` | Twenty-one independent reviews of 1 and 2 January 2027, and two scorings of the whole suite | `README.md` |
| `speed_20261231` | What makes the solvers faster, what does not, and the times before and after | `SPEED.md` |
| `cross_20261230` | Good ideas of one solver tried in the others: `R2.md`, `R3.md`, `r4/R4.md`, `r7/R7.md`, `r8/R8.md` | those five |
| `fidelity_2d`, `section_evidence`, `design_engine` | How far the results for sections can be trusted, against measurements | `READING.md` |
