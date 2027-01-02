# Validation

Every case that compares one of this project's solvers with a wind tunnel, a water tunnel, another program or an exact solution. Each case has its own folder with the reference values and their source, the set-up, our results, and a short report. Cases that fail are kept beside those that pass.

## Where the solvers are weak
The list below is long. These are the faults that matter most to a user; each links to a case that shows it.

- **Largest lift is too high by default.** The low-speed solver gives [9](low_speed/nlf0416_re4m_stall/README.md) to [22 %](low_speed/s814_re1_5m/README.md) too much, mostly two to four degrees late. An optional correction brings the sections tested with a smooth nose within 1 to 10 %, on one of them [for a wrong reason](low_speed/naca4412_re3m/README.md). The panel method is [9](panel_method/largest_lift_twelve_sections/README.md) to [11 %](panel_method/largest_lift_ten_more_sections/README.md) too high on average, and worst on very thick and very thin sections.
- **Drag in wind tunnels is too low near the stall, and in streams that are not very quiet.** At moderate lift it is mostly within 5 % once the disturbance level of the stream (Ncrit) suits the tunnel ([case](low_speed/nlf0416_re4m/README.md)). Near the stall it falls 11 to 30 % short, because the flow stays attached too long. The default assumes a very quiet stream; where that did not suit the tunnel the drag is [12](low_speed/nlf0416_re4m_stall/README.md) to [25 %](low_speed/naca4412_re3m/README.md) too low.
- **Drag in water tunnels is mostly 15 to 30 % too low up to 4 degrees and 44 to 47 % at 6,** with and without vapour; the lift is mostly too high ([case](hydrofoil_and_cavitation/naca66mod_9pc_wetted/README.md)). On the model with a rough nose, the roughness that our solvers leave out is enough for between half and all of the gap up to 4 degrees, judged by a wind tunnel on a [near twin](panel_method/naca66209_langley_panel/README.md). With a smooth nose the water tunnel lies well above that wind tunnel, which agrees with us; the reason is not known.
- **No solver knows the roughness of a wall.** With grains on the nose the drag is [about a fifth too low](panel_method/naca66209_langley_panel/README.md) and the largest lift [a quarter too high](controls_and_flaps/naca65415_flap25_rough/README.md).
- **Long vapour sheets come out too short** ([0.48 to 0.85 of the measured length](hydrofoil_and_cavitation/clarky_cavity_length/README.md)), and breathing ones [do not grow long enough](hydrofoil_and_cavitation/clarky_breathing_cavity/README.md). One short sheet, on the [9 % section](hydrofoil_and_cavitation/naca66mod_9pc_sheet/README.md), is right; those on a [thin plate](hydrofoil_and_cavitation/flat_plate_partial_cavity_theory/README.md) are 15 to 46 % too short by the vapour and 21 to 55 % by the pressure.
- **Slats at a low Reynolds number** give [37 to 52 % too much gain](controls_and_flaps/gaw1_slat15/README.md) in largest lift.
- **Drag of a section with slat and flap is too high:** [24 % on average and up to 33 %](controls_and_flaps/30p30n_lift/README.md) at the same lift, on the one section where it was compared.
- **The turbulence box does not help on a stalled wing section:** it is [worse than the steady method around it](lattice_boltzmann/box_naca4412_stalled/README.md).
- **The 3D lattice-Boltzmann solvers are for study, not for loads.** On the graphics card, walls of a body act [about one cell inside the fluid](lattice_boltzmann/gpu_body_wall/README.md), coarse cells have [four times the viscosity asked for](lattice_boltzmann/gpu_refined_viscosity/README.md) by default, and [strong shocks](lattice_boltzmann/gpu_shock_tube_39_directions/README.md) are wrong.

## All cases
<!-- index: written by tools/validation.jl, do not edit -->
**134 cases:** 34 agree, 82 agree in part, 15 do not agree, 3 did not settle.

### Low-speed sections

| Case | Compared with | What it shows | Verdict |
|---|---|---|---|
| [The flow solver beside the panel method: transition and drag](low_speed/beside_panel_program/README.md) | another method, not the truth | two quite different methods put transition at nearly the same place, but at the same lift their drag differs by 5 to 9 %, and at the same angle their lift by up to 11 % | partly (1 of 8) |
| [GA(W)-1 in two wind tunnels, Re 2 million](low_speed/gaw1_re2m/README.md) | two wind tunnels | the default's lift lies above both tunnels': by 7 and 16 % up to 8 degrees, by 12 and 14 % at the top; the tunnels themselves differ by up to 0.08 in lift up to 8 degrees | **does not agree** |
| [NACA 0012 with natural transition, Re 2 to 9 million](low_speed/naca0012_free_transition_ladson/README.md) | wind tunnel | how much the drag hangs on the stream's disturbances: right within 10 % with the tunnel's own level, 15 to 22 % too low with the default | partly (5 of 6) |
| [NACA 0012 against seven other programs, Spalart-Allmaras model, Re 6 million](low_speed/naca0012_nasa_codes_sa/README.md) | other programs, same equations | the second turbulence model gives the loads, wall pressure and friction of seven other programs, up to 15 degrees | partly (11 of 12) |
| [NACA 0012 against three other programs, SST model, Re 6 million](low_speed/naca0012_nasa_codes_sst/README.md) | other programs, nearly the same model | with nearly the same turbulence model the solver gives the drag, wall pressure and friction of NASA's own programs; the lift at 15 degrees hangs on the Mach number conversion | partly (9 of 10) |
| [NACA 0012: wall pressure in the NPL tunnel, Re 2.9 million](low_speed/naca0012_pressure_npl/README.md) | wind tunnel | the pressure along the upper side is right behind the first tenth of the chord; at the nose it is off by enough to miss the limit at 10 degrees | partly (2 of 3) |
| [NACA 0012 with natural transition in the NPL tunnel, Re 2.9 million](low_speed/naca0012_re2_9m_npl/README.md) | wind tunnel | the same section in a second tunnel: lift right, drag lower than this tunnel measured | partly (1 of 3) |
| [NACA 0012 with grit strips, Re 6 million, to the stall](low_speed/naca0012_re6m_tripped/README.md) | wind tunnel | the most used check of a tripped section: lift and drag below the stall, and a largest lift that depends on how the first few per cent of the chord are treated | partly (6 of 8) |
| [One section on two kinds of mesh: curved rows, and triangles outside the wall rows](low_speed/naca0012_two_mesh_types/README.md) | same program, other mesh | with the mesh maker of 29 December the mesh for slats and flaps gave the loads of the normal mesh within 0.5 % on the finest level; today's, with a trailing edge 0.25 % thick, gives 1.7 % more lift and 1.1 % less drag, and the cause is open | partly (3 of 5) |
| [NACA 4412 near the stall, against NASA's code](low_speed/naca4412_nasa_code/README.md) | other programs, nearly the same model | separated flow with nearly the same turbulence model in three programs: the lift agrees with both of NASA's, the place of separation with CFL3D's; the drag is 1.9 % below the one and 4.6 % below the other; a laminar stretch of 1 % at the nose alone takes 6 % off the drag | partly (9 of 10) |
| [NACA 4412 up to the stall, Re 3 million](low_speed/naca4412_re3m/README.md) | wind tunnel | the default gives a fifth too much largest lift and a quarter too little drag; the stall correction brings the largest lift within 1 %, for a wrong reason | **does not agree** |
| [NACA 4412: separated flow at the trailing edge, hot-wire measurements](low_speed/naca4412_separation/README.md) | wind tunnel | why the optional stall correction can give a good largest lift for a wrong reason: here it separates far too early | partly (1 of 3) |
| [NACA 63(3)-618, Re 1.5 million](low_speed/naca633618_re1_5m/README.md) | wind tunnel | a section whose lift stays flat for eight degrees past the stall: the default is 12 % too high, the stall correction 7 % too low, and both have a quarter too little drag or far too much | partly (1 of 4) |
| [NLF(1)-0416: the optional stall correction against its authors' calculation](low_speed/nlf0416_published_stall_model/README.md) | other program, same correction on a slightly different SST model | the published stall correction is built in as its authors describe it: same largest lift within 1 %, one degree later | partly (3 of 4) |
| [NLF(1)-0416: place of transition at Re 1 million](low_speed/nlf0416_re1m_transition/README.md) | wind tunnel | where the boundary layer turns turbulent when a laminar bubble ends the laminar flow | agrees |
| [NLF(1)-0416 with natural transition, Re 4 million](low_speed/nlf0416_re4m/README.md) | wind tunnel | lift, drag and the length of laminar flow of a natural-laminar section, up to just before the stall | agrees |
| [NLF(1)-0416 at the stall, Re 4 million](low_speed/nlf0416_re4m_stall/README.md) | wind tunnel | the default gives 9 % too much largest lift, two degrees late; with the stall correction it is 5 % too low | partly (2 of 5) |
| [S805, 13.5 % thick wind-turbine section, Re 1 million](low_speed/s805_re1m/README.md) | wind tunnel | natural transition in a quiet tunnel, well predicted without any tuning; the default's largest lift is 14 % too high, with the stall correction 2 % too low | partly (5 of 6) |
| [S814, 24 % thick wind-turbine section, Re 1.5 million](low_speed/s814_re1_5m/README.md) | wind tunnel | a thick section that stalls gently from the trailing edge: the default gives a fifth too much largest lift, four degrees late; the stall correction 3 % too little | partly (2 of 6) |

### Controls, slats and flaps

| Case | Compared with | What it shows | Verdict |
|---|---|---|---|
| [30P-30N: slat, main element and flap, Re 5 million](controls_and_flaps/30p30n_lift/README.md) | wind tunnel | lift and largest lift of a section with two slots are right; the drag is 14 % too low at 0 degrees and up to a third too high above, and the pressures near the largest lift miss the limit | partly (4 of 13) |
| [30P-30N beside CFL3D with nearly the same turbulence model](controls_and_flaps/30p30n_second_program/README.md) | other program | the same section in another program with nearly the same turbulence model: close near the largest lift, up to 10 % less lift at low angles | partly (2 of 3) |
| [GA(W)-1 with a 20 % aileron, Re 2.2 million](controls_and_flaps/gaw1_aileron20/README.md) | wind tunnel | how much an aileron changes the largest lift, with and without the stall correction | partly (16 of 24) |
| [GA(W)-1 with a slotted flap at 35 degrees, three widths of the slot](controls_and_flaps/gaw1_flap30_three_gaps/README.md) | wind tunnel | how the width of the slot changes the lift, and where the flow leaves the flap | partly (9 of 10) |
| [GA(W)-1 with a slotted flap at four angles, Re 2.2 million](controls_and_flaps/gaw1_fowler29/README.md) | wind tunnel | largest lift with a slotted flap within 2.5 % at three of four flap angles; at low angles of attack up to 12 % too little lift, with the computed flow leaving the flap early; the sudden loss of lift after the top is missed | partly (8 of 11) |
| [GA(W)-1 with a slotted flap in a second tunnel, Re 0.62 million](controls_and_flaps/gaw1_fowler29_second_tunnel/README.md) | wind tunnel | the slotted flap at a low Reynolds number, in another tunnel | partly (5 of 6) |
| [GA(W)-1 with a slat, alone and with a slotted flap, Re 0.62 million](controls_and_flaps/gaw1_slat15/README.md) | wind tunnel | the largest lift gained by a slat, which we overrate by 37 to 52 % at this low Reynolds number | partly (1 of 8) |
| [NACA 0009 with a plain flap, Re 1.34 million](controls_and_flaps/naca0009_flap25/README.md) | wind tunnel | a thin section with a plain flap: lift at 0 degrees right at 20 degrees of flap, largest lift far too high; the measurement is a poor judge of it | partly (3 of 5) |
| [NACA 0012 with its trailing edge cut off, Re 6 million](controls_and_flaps/naca0012_cut_edges/README.md) | wind tunnel | the drag added by a thick trailing edge: 15 % too much for a thin one, within the limit, a third too little for a thick one; numbers from notes of old runs, the repeat is queued | partly (1 of 2) |
| [NACA 63(3)-618 with a Gurney flap, Re 1.5 million](controls_and_flaps/naca633618_gurney/README.md) | wind tunnel | how much lift and drag a small flap at the trailing edge adds; numbers from notes of old runs, the repeat is queued | partly (9 of 10) |
| [NACA 65(2)-415 with a plain flap and a rough nose, Re 2.2 million](controls_and_flaps/naca65415_flap25_rough/README.md) | wind tunnel | a section with a rough nose: the largest lift is overrated by a quarter, because the grains are not modelled | partly (7 of 21) |
| [NACA 65(2)-415 with a plain flap and a smooth nose, Re 2.2 million](controls_and_flaps/naca65415_flap25_smooth/README.md) | wind tunnel | a smooth section with a plain flap: with the stall correction the largest lift is within 3 %, without it 14 to 16 % too high | partly (7 of 17) |

### Transonic sections

| Case | Compared with | What it shows | Verdict |
|---|---|---|---|
| [NACA 0012 at low speed against NASA's programs, Spalart-Allmaras, 10 degrees](transonic/naca0012_10deg_nasa_codes_sa/README.md) | other program, same equations | lift, drag, wall pressure and friction at 10 degrees lie within the limits; part of the good drag comes from a constant chosen on this very flow | agrees |
| [NACA 0012 at 6 degrees with computed transition: transonic solver against the panel method](transonic/naca0012_6deg_transition_two_codes/README.md) | other program of this repository, other equations | the transonic solver finds transition on the upper side where the panel method does; on the lower side, where the laminar layer separates near the tail, 3 % of the chord earlier | partly (1 of 4) |
| [NACA 0012 up to the largest lift, Mach 0.15, Re 6 million](transonic/naca0012_re6m_largest_lift/README.md) | wind tunnel | largest lift within 1 % and 0.7 degrees, when the angle is raised slowly from attached flow; partly for a wrong reason, see the report | agrees |
| [NACA 0012 at low speed against NASA's programs, SST, 0, 10 and 15 degrees](transonic/naca0012_re6m_nasa_codes/README.md) | other program, same equations | the lift is within 1 % at all three angles; the drag is right at 0 degrees and 3.5 and 5 % too high at 10 and 15, where 2 % is allowed; at 15 degrees pressure and friction miss as well | partly (8 of 12) |
| [NACA 0012, Re 6 million: the transonic against the low-speed solver](transonic/naca0012_re6m_two_solvers/README.md) | another solver of this repository | two programs with different equations, meshes and methods give the same lift within 1 % up to the stall; the drag differs by 7 % | partly (4 of 6) |
| [NLF(1)-0416 with natural transition in the transonic solver: no steady answer](transonic/nlf0416_re4m_transonic_solver/README.md) | wind tunnel | a limit of the transonic solver: at Mach 0.1 with long laminar flow it does not come to rest; the low-speed solver does | **not settled** |
| [ONERA OAT15A at 2.5 degrees with the explicit method: unsettled equations](transonic/oat15a_2p5deg_time_marching/README.md) | wind tunnel | the shock stands 5 % of the chord too far back on both meshes; after 750,000 steps the mass balance was still open by about 1 % | **not settled** |
| [ONERA OAT15A at 2.5 and 3.0 degrees: wall pressure below the onset of the swinging shock](transonic/oat15a_mean_pressures/README.md) | wind tunnel | the pressures lie within 0.05 of the measured ones on the mean, but the shock stands 3 to 4 % of the chord too far back | partly (2 of 4) |
| [RAE 2822, Case 10: a stronger shock, Mach 0.75](transonic/rae2822_case10/README.md) | wind tunnel | lift, drag, shock and mean pressure lie inside their limits, the moment just outside, against the measured value without wall correction | partly (4 of 5) |
| [RAE 2822, Case 6: supercritical section with a shock, Mach 0.73](transonic/rae2822_case6/README.md) | wind tunnel | the shock stands 4 % of the chord too far forward and the lift is 6 % too low at the usual free-air conditions of this case; the angle explains the lift, but only a fifth of the shock's error | partly (4 of 6) |
| [RAE 2822, Case 9: supercritical section with a strong shock, Mach 0.73](transonic/rae2822_case9/README.md) | wind tunnel | at the usual free-air conditions of this standard case lift, drag, shock and pressures lie well inside their limits; the pitching moment misses its limit by a hair, against the measured value without wall correction | partly (4 of 5) |
| [RAE 2822, Case 9, with the explicit method: good numbers, unsettled equations](transonic/rae2822_case9_time_marching/README.md) | wind tunnel | lift, drag and shock lie close to the tunnel, but after 500,000 to 750,000 steps the mass balance was still open by 0.6 to 0.7 %: use the implicit method | **not settled** |

### Hydrofoils and cavitation

| Case | Compared with | What it shows | Verdict |
|---|---|---|---|
| [Clark-Y 11.7 %: a vapour cavity that breathes](hydrofoil_and_cavitation/clarky_breathing_cavity/README.md) | water tunnel | the largest length of the breathing cavity is only 0.44 to 0.76 of the measured one; how often it breathes agrees within 9 % after a conversion of ours, and is 29 to 58 % too high against the numbers as printed | **does not agree** |
| [Clark-Y 11.7 %: length of the vapour sheet](hydrofoil_and_cavitation/clarky_cavity_length/README.md) | water tunnel | the steady sheets are too short (0.48 to 0.85 of the tunnel's length), and the longer ones are not found at all | **does not agree** |
| [Clark-Y 11.7 %: wall pressure under a vapour sheet](hydrofoil_and_cavitation/clarky_cavity_pressure/README.md) | water tunnel | the sheet ends too early at 10 degrees, where the pressure is wrong by up to 0.74, and too late at 8 degrees | **does not agree** |
| [Clark-Y 11.7 % in water, without vapour: wall pressure](hydrofoil_and_cavitation/clarky_wetted_pressure/README.md) | water tunnel | wall pressure without vapour: mean distance 0.053 at 4 degrees and 0.064 at 6 degrees, both just outside the limit of 0.05 | **does not agree** |
| [A vapour sheet on a thin plate against Acosta's theory](hydrofoil_and_cavitation/flat_plate_partial_cavity_theory/README.md) | theory (linear, without friction or thickness) | the computed sheet is 15 to 46 % shorter than the theory's (21 to 55 % by the pressure) and raises the lift far less; runs with ten times the usual vapour rate | partly (1 of 3) |
| [Our hydrofoil section C97 in two of our solvers, six conditions](hydrofoil_and_cavitation/hydrofoil_c97_two_solvers/README.md) | another solver of ours | both solvers leave room at all six conditions, but the least room of the second (0.0017) is smaller than the difference between them (0.007 to 0.009); drag 2.0 to 3.4 % apart | partly (1 of 2) |
| [Hydrofoil solver on three meshes](hydrofoil_and_cavitation/hydrofoil_mesh_convergence/README.md) | own finer mesh | the design mesh gives drag within 0.8 %, lift within 0.05 % and the lowest pressure within 0.001 of a mesh four times as large; the lift converges slowly | partly (4 of 5) |
| [A hydrofoil section in three of our solvers](hydrofoil_and_cavitation/hydrofoil_three_solvers/README.md) | other program | lowest pressure at the required lift within 0.01 on average; at the same angle drag 1.6 % apart on average, but 3.5 to 5 % more lift than the low-speed solver | partly (2 of 3) |
| [NACA 0012 against NASA's comparison programs, hydrofoil solver](hydrofoil_and_cavitation/naca0012_nasa_codes/README.md) | other program | lift and wall pressure agree at 0 and 10 degrees, drag at 0 degrees too; at 10 degrees the drag is 4 % (SST) and 6 % (SA) too high | partly (7 of 9) |
| [NACA 0012 in water: where the flow turns turbulent](hydrofoil_and_cavitation/naca0012_natural_transition/README.md) | another program of this project | transition lies within 0.02 chord of the panel program's and the drag within 2 %, but the lift is 6 to 7 % higher | partly (2 of 4) |
| [NACA 0012 at 0 degrees: the older cavitation solver against NASA's programs](hydrofoil_and_cavitation/naca0012_older_solver/README.md) | three NASA programs | drag, friction and pressure of the older solver agree with NASA's when the cells at the wall are thin enough; 10 degrees was never finished | agrees |
| [NACA 0012 at Reynolds number 1000: the swinging laminar wake](hydrofoil_and_cavitation/naca0012_re1000_wake/README.md) | published computations | mean lift and drag and the frequency of the wake are right at Re 1000; at 10 degrees the swing of the lift had not settled when the run ended | partly (5 of 6) |
| [NACA 0015: when does vapour first appear?](hydrofoil_and_cavitation/naca0015_inception/README.md) | water tunnel | the cavitation number at which vapour first appears: between the tunnel's two values at 4 degrees, 10 and 12 % too high at 6 and 8 degrees; inside the wide limits written before, outside the common one | partly (3 of 4) |
| [NACA 66-209 in the Langley wind tunnel: drag with predicted transition](hydrofoil_and_cavitation/naca66209_langley_free_transition/README.md) | wind tunnel | at 4 degrees the drag with predicted transition is 11 % too high, just outside the limit; at 5 degrees the place of transition never comes to rest, so there is no result | **does not agree** |
| [NACA 66(mod)-312 in water: a section with much laminar flow](hydrofoil_and_cavitation/naca66mod312_laminar/README.md) | another program of this project | where the calculation settles, transition agrees, but the lift is 6.5 to 8 % higher, and without laminar flow 30 % higher; at two of four cases it does not settle | partly (1 of 5) |
| [NACA 66(mod)-312 at 8 degrees: clouds of vapour with the older solver](hydrofoil_and_cavitation/naca66mod312_older_solver/README.md) | water tunnel | clouds leave the sheet, but the sheet grows to the whole chord instead of 0.60 and the pressure swings too slowly (2.7 passages instead of 2.0) | **does not agree** |
| [NACA 66(mod)-312 in a narrow water tunnel: the vapour sheet at 6 degrees](hydrofoil_and_cavitation/naca66mod312_sheet/README.md) | water tunnel | the computed sheet swings between 0.30 and 0.48 chord where the tunnel's stays near 0.30, and it lowers the lift where the tunnel's raises it | partly (1 of 4) |
| [NACA 66(mod)-312 in a narrow water tunnel, without vapour](hydrofoil_and_cavitation/naca66mod312_wetted/README.md) | water tunnel | at 6 degrees in a narrow tunnel the lift is 21 % too high, the drag 44 % too low and the suction too strong over the whole chord | **does not agree** |
| [NACA 66(MOD), 9 % thick, in a water tunnel: the older cavitation solver](hydrofoil_and_cavitation/naca66mod_9pc_older_solver/README.md) | water tunnel | drag without vapour 29 % too low once the nose is resolved; with vapour the middle sheet comes out about right, the shorter one too long, the longest collapses | partly (3 of 7) |
| [NACA 66(MOD) 9 % with a vapour sheet over a fifth of the chord](hydrofoil_and_cavitation/naca66mod_9pc_sheet/README.md) | water tunnel | a short steady vapour sheet: its end and the wall pressure agree, lift within 4 %, drag 29 % too low | partly (3 of 4) |
| [NACA 66(MOD) 9 % in a water tunnel, without vapour](hydrofoil_and_cavitation/naca66mod_9pc_wetted/README.md) | water tunnel | wall pressure agrees (0.04 mean distance), lift 5.5 % too high, drag 28 % too low; the roughness our solvers leave out is enough for between half and all of the gap up to 4 degrees | partly (1 of 3) |

### Panel method (JXfoil)

| Case | Compared with | What it shows | Verdict |
|---|---|---|---|
| [Largest lift and drag of twelve more sections, chosen by a reviewer](panel_method/largest_lift_ten_more_sections/README.md) | wind tunnel | largest lift 9 % too high on average on ten of twelve sections, 11 % on all twelve; 15 to 23 % on sections 24 % thick and up to 51 % on one 6 % thick; drag at a given lift within 5 % on average | partly (3 of 10) |
| [Largest lift and smallest drag of twelve NACA sections](panel_method/largest_lift_twelve_sections/README.md) | wind tunnel | smallest drag within 4 % on average; largest lift 9 % too high on average and up to 25 %, half the error of XFOIL's equations; not a judge of the stall | partly (5 of 7) |
| [Drag and largest lift at Reynolds numbers of 100 000 to 300 000](panel_method/low_reynolds_three_sections/README.md) | wind tunnel | drag within 7 % on average, better than with XFOIL's equations; largest lift worse than with them, and one wrong answer called converged | partly (8 of 11) |
| [NACA 0012 at Re 2 to 9 million, panel method against Ladson's tunnel data](panel_method/naca0012_ladson_panel/README.md) | wind tunnel | drag with strips within 5 % (root mean square), without strips within 6 % at Re 2 million but 6 to 27 % off at 4 to 9 million; largest lift at Re 2 and 4 million within 3 %; the lift rises 6 to 9 % too steeply with the angle, up to 0.09 too high | partly (11 of 23) |
| [NACA 4412 in a water tunnel at Re 0.8 to 1.3 million, without vapour, panel method](panel_method/naca4412_water_1956/README.md) | water tunnel | in attached flow lift 13 to 22 % too high, drag 12 to 41 % off in the mean, mostly too low; only the largest lift agrees, 3 % too low, where the two curves cross; the stream of this tunnel is not known | partly (1 of 8) |
| [NACA 65(2)-415 with a plain flap of 5 degrees, panel method](panel_method/naca65415_flap5_panel/README.md) | wind tunnel | smooth surface: lift, zero-lift angle and the gain by the flap within the limits, drag 15 % off and only just inside this case's own limit of 15 %, wider than the common 10 %; rough surface: drag 14 to 17 % too low, and the gain not settled in the number of panels | partly (11 of 14) |
| [NACA 66(1)-012 in a water tunnel at Re 1.2 to 1.65 million, without vapour, panel method](panel_method/naca66012_water_1956/README.md) | water tunnel | lift 17 to 20 % too high, drag 13 to 26 % off in the mean, mostly too low | **does not agree** |
| [NACA 66-209 at Re 3 to 9 million, smooth and rough, panel method against the Langley tunnel](panel_method/naca66209_langley_panel/README.md) | wind tunnel | smooth: drag within about 3 % at Re 6 and 9 million, 10.5 % off at 3 million; with a rough nose 19 % too low, because the program knows no roughness | partly (2 of 4) |
| [Exact derivatives of the panel method against differences of two calculations](panel_method/panel_method_derivatives/README.md) | the same program, differences | the derivatives of the lift by thickness and camber are right to 7 digits without friction in double precision, and to 1 % with friction for camber and angle; for thickness with friction not decided; a limit that single precision cannot meet was missed | partly (4 of 7) |
| [Where the flow turns turbulent: four sections, panel method against tunnels](panel_method/transition_position_panel/README.md) | wind tunnel | with the usual Ncrit 9 the computed transition lies 0.04 to 0.05 of the chord too far back on average, 0.13 on the lower side of the NACA 0012 (three points); single points up to 0.34 too far back, and up to 0.52 too far forward on the S805 | partly (3 of 4) |
| [Calculations at a given lift, and the moment on a flap's hinge, against the program XFOIL](panel_method/xfoil_fixed_lift_and_hinge_moment/README.md) | other program | the answer at a given lift is XFOIL's, also when Reynolds and Mach number change with the lift; the hinge moment equals XFOIL's to five or six decimals | agrees |
| [The outline of a plain flap, against the program XFOIL](panel_method/xfoil_flap_outline/README.md) | other program | our flap is cut a little differently from XFOIL's on the side that opens: unimportant with strips, but up to 0.012 in lift and a mean of 3 % in drag with free transition | partly (4 of 13) |
| [Strips that force transition, against the program XFOIL](panel_method/xfoil_forced_transition/README.md) | other program | forced transition on either side gives XFOIL's lift, drag and moment to the last printed digit or next to it | agrees |
| [Changing and repanelling a section, against the program XFOIL](panel_method/xfoil_geometry_tools/README.md) | other program | a section changed, blended or repanelled by our tools is the section XFOIL makes, to 0.00004 chord at worst and mostly to a millionth | agrees |
| [Sections designed from a wanted speed, against the program XFOIL](panel_method/xfoil_inverse_design/README.md) | other program | designing a section from a wanted speed gives XFOIL's section; with conditions on the ends, or next to a sharp edge, the two differ by up to 0.00009 chord | partly (3 of 5) |
| [Compressible flow below the speed of sound, against the program XFOIL](panel_method/xfoil_mach/README.md) | other program | the correction for the Mach number gives XFOIL's lift within 0.0003 and its drag and moment to the last printed digit, at all 80 points with a boundary layer, and its lift and moment at 27 without | agrees |
| [Polars against the program XFOIL, free and fixed transition](panel_method/xfoil_polars/README.md) | other program | the panel method, set to XFOIL's equations, gives XFOIL's lift, drag, moment and transition, and still answers near the stall where XFOIL stops | agrees |

### Lattice-Boltzmann solvers

| Case | Compared with | What it shows | Verdict |
|---|---|---|---|
| [Turbulent channel, friction Reynolds number 1000, setting of the wall unchanged](lattice_boltzmann/box_channel_retau1000/README.md) | direct simulation | the wall's setting, fitted at 2000, holds at half the Reynolds number | agrees |
| [Turbulent channel, friction Reynolds number 2000, walls at four angles](lattice_boltzmann/box_channel_retau2000/README.md) | direct simulation | mean speed of a turbulent channel with walls at any angle to the grid, with one setting of the wall; the setting was chosen on this case | agrees |
| [Turbulent channel, friction Reynolds number 5200, setting of the wall unchanged](lattice_boltzmann/box_channel_retau5200/README.md) | direct simulation | the wall's setting, fitted at 2000, gives the right mean speed at a Reynolds number two and a half times as high, but with walls at 14 degrees the run breaks down | partly (5 of 6) |
| [Turbulent layer on a flat plate: friction behind a made-up inflow](lattice_boltzmann/box_flat_plate_friction/README.md) | correlation | made-up eddies do not spoil a layer that starts with the right friction: after one chord it is right within a tenth; its shear stress needs 40 cells in the layer | partly (5 of 6) |
| [A mixing layer alone, between two streams](lattice_boltzmann/box_free_shear_layer/README.md) | direct simulation | a grown layer mixes as known after a weak start and a fifth too weakly after a strong one; a young one, up to five times its first thickness, half as strongly again | partly (1 of 3) |
| [Stalled wing section NACA 4412, turbulence box over its rear](lattice_boltzmann/box_naca4412_stalled/README.md) | wind tunnel | a failure: the box keeps the flow on the surface where it leaves it in the tunnel; worse than the steady method around it | **does not agree** |
| [NASA's wall-mounted hump, flow that leaves the wall and returns](lattice_boltzmann/box_nasa_hump/README.md) | wind tunnel | length of the separated flow within 2 %; the speed profiles behind the hump are off by twice what was allowed | partly (2 of 3) |
| [Patches of finer cells in the turbulence box](lattice_boltzmann/box_patch_consistency/README.md) | exact solution | a stream, a wave and a vortex cross the edge of a patch without a visible trace; smooth flows in thick fluid only, which did not show a fault that came out in turbulent flow | agrees |
| [Walls at any angle to the grid: uniform stream and linear shear](lattice_boltzmann/box_tilted_wall_exact/README.md) | exact solution | a wall cut through the cells at any angle leaves a uniform stream alone and loses neither mass nor momentum | agrees |
| [Flow without friction over a wavy wall](lattice_boltzmann/box_wavy_wall_potential/README.md) | exact solution | pressure on a curved wall within 2 % of its swing at 40 cells a wave, falling when the cells are halved; on the finest cells the default setting blows up | partly (6 of 7) |
| [Where a wall given as a body acts, and its friction (3D card solver)](lattice_boltzmann/gpu_body_wall/README.md) | exact solution | walls given as a body act 0.6 to 1.3 cells inside the fluid, and the default friction is 0.19 to 0.71 of the exact one | **does not agree** |
| [Walls that stop the flow at once (3D card solver)](lattice_boltzmann/gpu_moving_plate/README.md) | exact solution | walls without slip slow a stream as they should, with layers only four to six cells thick; where two cell sizes meet a wall the default transfer spoils the cells at the wall | partly (6 of 9) |
| [Viscosity of the coarse cells in a refined mesh (3D card solver)](lattice_boltzmann/gpu_refined_viscosity/README.md) | exact solution | with more than one cell size the default gives the coarse cells four times the viscosity asked for; an option cures it | partly (3 of 4) |
| [A refined mesh moved across the edge of a repeating box (3D card solver)](lattice_boltzmann/gpu_refinement_translation/README.md) | self-consistency | where the finer cells lie does not matter, not even on the edge of a repeating box; the 39-direction lattice cannot carry a uniform stream through two cell sizes | partly (7 of 9) |
| [Shock tube on the 39-direction lattice (3D card solver)](lattice_boltzmann/gpu_shock_tube_39_directions/README.md) | exact solution | that this lattice, as set up here, does not carry the temperature of a strong shock: the gas behaves almost as if its temperature were constant | **does not agree** |
| [Turbulent channel on coarse cells, with and without the wall function](lattice_boltzmann/octree_channel_wall_function/README.md) | direct simulation | the octree solver's wall function makes coarse turbulent walls worse, not better: do not use it | **does not agree** |
| [Cylinder in a channel, steady and shedding vortices](lattice_boltzmann/octree_cylinder_in_channel/README.md) | other calculation | drag and pressure of a round body in a steady flow, and our first check of a shedding frequency | partly (5 of 6) |
| [Cylinder from wall to wall in a square channel](lattice_boltzmann/octree_cylinder_in_square_channel/README.md) | other calculation | what happens where a body meets a side wall of the octree solver's box: the cells there stay coarse | **does not agree** |
| [Waves, a vortex and mass across a change of cell size](lattice_boltzmann/octree_level_interface/README.md) | exact solution | a vortex crosses a change of cell size almost untouched, but the solver does not keep the mass exactly there | partly (7 of 10) |
| [Decay of a shear wave: is the viscosity the one asked for?](lattice_boltzmann/octree_shear_wave/README.md) | exact solution | the viscosity of the flow is the one asked for within 0.1 % at 64 cells a wave, and within about 0.3 % in single precision | agrees |
| [Sphere at Reynolds number 100](lattice_boltzmann/octree_sphere_re100/README.md) | other calculation | drag of a smooth body in a slow, thick flow, on cells of up to five sizes | agrees |
| [What the collision's stabiliser costs](lattice_boltzmann/octree_stabiliser_damping/README.md) | exact solution | the default stabiliser costs 2 % of viscosity in thick fluid, but 23 % in thin fluid at 16 cells a wave, and its strong setting triples the viscosity | partly (3 of 7) |
| [Decay of the Taylor-Green vortex in two dimensions](lattice_boltzmann/octree_taylor_green/README.md) | exact solution | second order in the cell size for a flow with vortices | agrees |
| [Laminar flow between tilted plates](lattice_boltzmann/octree_tilted_channel/README.md) | exact solution | the wall of a body given as triangles is of second order at any angle about the flow direction (a stream across the grid is not tested); with only 6 cells across, its place is off by 0.06 cells | partly (4 of 5) |
| [Shocks that run and shocks that stand](lattice_boltzmann/thermal_normal_shock/README.md) | exact solution | a running shock has the right speed and a standing one stays in its place, also on a change of cell size | agrees |
| [Shock tubes of Sod and Lax](lattice_boltzmann/thermal_shock_tubes/README.md) | exact solution | shocks, contact and expansion land in the right place with the right strength, also over a change of cell size | agrees |
| [A vortex carried through a box](lattice_boltzmann/thermal_vortex/README.md) | exact solution | second order in smooth flow, mass kept to the last digit, also with two cell sizes; but 32 cells a side flatten the vortex | agrees |

### Code verification (exact solutions, other codes)

| Case | Compared with | What it shows | Verdict |
|---|---|---|---|
| [Sections with a blunt trailing edge: the app's mesh against a mesh made in one piece](code_verification/blunt_edge_mesh_check/README.md) | same program, other mesh | the mesh of blunt sections keeps the true nose; results on the mesh used before 26 December 2026 had up to 3 % too much drag | partly (14 of 15) |
| [A single bubble: collapse and oscillation](code_verification/bubble_collapse_and_oscillation/README.md) | exact solution | the optional bubble model gives the exact collapse time and the exact frequency; no cavity flow in this folder uses it | agrees |
| [Sections written as CAD files and read back](code_verification/cad_export_roundtrip/README.md) | exact curve | a section exported as STEP or IGES is the same curve to a millionth of a millionth of a millimetre | agrees |
| [Box with a sliding lid, Reynolds number 100](code_verification/cavity_re100/README.md) | published solution by another program | a complete laminar flow with walls and eddies, within 0.03 % of a much finer published solution | agrees |
| [Box with a sliding lid, Reynolds number 1000](code_verification/cavity_re1000/README.md) | published solution by another program | a complete laminar flow with walls and eddies, within 0.17 % of a much finer published solution | agrees |
| [Flow between a resting and a moving wall, on distorted cells](code_verification/couette_distorted/README.md) | exact solution | the error that distorted cells bring into a shear flow along walls falls as second order | agrees |
| [Exact derivatives of lift and drag](code_verification/exact_sensitivities/README.md) | own repeated runs | one extra solve gives the derivatives of lift, drag and moment by angle, transition points and shape | partly (5 of 6) |
| [How far away the far boundary must be, and the vortex placed on it](code_verification/far_field_vortex/README.md) | exact solution and same program, larger region | lift and drag in the normal region of 60 chords are within 0.2 % of a region twice as large; the vortex on its boundary has the right sign and strength; the two misses are runs without it | partly (12 of 14) |
| [Turbulent flat plate against NASA's programs](code_verification/flat_plate_nasa/README.md) | other programs | the turbulence model and the wall give the friction of a flat plate within 1.6 % of three other programs, on a grid of 13056 cells | agrees |
| [Hydrofoil solver: exact derivatives for design](code_verification/hydrofoil_exact_derivatives/README.md) | our own solver, differences | the derivatives of lift, drag and lowest pressure that steer a hydrofoil design are right to 0.05 %, and to 5 % or better when transition moves too | agrees |
| [Hydrofoil solver: how fast the error falls on finer meshes](code_verification/hydrofoil_made_up_flow/README.md) | exact solution | flow without friction and the forming of vapour are second order, also across the seam behind the edge without friction; every other part is not, as delivered, and the turbulence quantities do not improve at all on curved meshes | partly (3 of 14) |
| [Hydrofoil solver: order of the time scheme](code_verification/hydrofoil_time_step_order/README.md) | theory | the default scheme is first order and the optional one second order, also in a flow with vapour; the optional one needs its correction step, and its error in lift stops falling at 3e-7 | partly (9 of 10) |
| [The laminar layer behind the prediction of transition](code_verification/laminar_layer_exact/README.md) | exact solution | separation is found within 4 % of the exact place; on a flat plate transition comes a third too late, a property of XFOIL's relations that the solver uses | partly (8 of 10) |
| [Made-up exact flow in a closed box](code_verification/mms_closed_box/README.md) | exact solution | errors of velocity and pressure fall fourfold when the cells are halved, on distorted cells with boundaries | agrees |
| [Made-up exact flow in a periodic box](code_verification/mms_periodic_box/README.md) | exact solution | the scheme inside the flow, without boundaries, is second-order accurate on distorted cells | agrees |
| [Zigzag pressures](code_verification/odd_even_pressure/README.md) | theory | inside the flow the pressure is as smooth as the exact one; near walls a small zigzag stays, and the test without the cure could not be completed | partly (1 of 3) |
| [The older cavitation solver: waves, a carried spot of vapour, and the source term](code_verification/older_solver_small_tests/README.md) | exact solution | the two ends of the channel behave as they should; waves run 2 to 4 % too slow or too fast, a carried spot of vapour disturbs the pressure more on finer meshes, and vapour forms with first order in time only | partly (4 of 8) |
| [One answer, several ways to it](code_verification/one_answer_several_ways/README.md) | own program, other procedure | the settled flow does not depend on the procedure, the time step, the relaxation or the steady mode | agrees |
| [Flow through a channel, driven by a constant force](code_verification/poiseuille/README.md) | exact solution | wall friction balances a known force, and the error is exactly the one that theory gives for this scheme | agrees |
| [The same answer on the processor and on the graphics card](code_verification/processor_and_card/README.md) | own program, other device | the processor and the graphics card settle on the same lift and drag; step by step they agree to the rounding of the numbers | partly (4 of 6) |
| [Small disturbances of a steady flow near the stall](code_verification/small_disturbance_growth/README.md) | theory (linear stability of the same equations) | the program that tells whether a settled flow would last predicts how a small disturbance dies away | partly (6 of 7) |
| [Decaying vortices](code_verification/taylor_green/README.md) | exact solution | a flow that changes in time loses its energy at the right rate; the scheme adds next to no friction of its own on a fine mesh | agrees |
| [Order of the time scheme](code_verification/time_step_order/README.md) | theory | halving the time step halves the error in time, as designed: first order, so unsteady flows need short steps | agrees |
| [Exact matrix of the transonic solver against differences of its equations](code_verification/transonic_exact_matrix/README.md) | differences of the same equations | the matrix that the design programs use belongs to the flow equations: each equation by itself to 5e-8, limit 1e-6, with and without limiter | agrees |
| [Transonic solver: uniform stream, linear and smooth fields, source terms](code_verification/transonic_free_stream_and_source_terms/README.md) | theory | uniform stream, second order on distorted meshes and source terms as they must be; one error of 2e-12 in the linear field misses its limit of 1e-12 | partly (9 of 10) |
| [Order of the time scheme of the transonic solver](code_verification/transonic_time_step_order/README.md) | theory | second order in lift, drag, velocity and eddy viscosity when the flow changes smoothly; right after a sudden jump, while sound runs to and fro, shorter steps do not bring the lift closer | partly (7 of 10) |

<!-- end of index -->

## How to read a verdict
- **Agrees:** every compared quantity lies within its limit. **Partly:** some do; the list says how many of how many. **Does not agree:** none does. **Did not settle:** the calculation never reached a steady answer.
- **Review.** Where a page names an independent reviewer, that is an AI assistant that did not build the case and checked it under written rules. Nobody from outside the project has reviewed these cases.
- **Validation** compares with a measurement and asks whether the model describes nature. **Verification** compares with an exact solution or another program with the same equations and asks whether the equations are solved rightly.
- A limit written before the run counts for more than one set later. Each report says which it is. Where none was written before the run, these common limits hold. They were set on 1 January 2027, before the cases were collected here:

| Quantity | Measurement | Exact solution or other program |
|---|---|---|
| lift at a given angle, attached flow | 5 % | 1 % |
| drag, attached flow, mean over a polar | 10 % | 2 % |
| largest lift | 5 % | 2 % |
| angle of largest lift | 1.5 degrees | 0.5 degrees |
| pitching moment | 0.01 | 0.002 |
| transition position | 0.05 chord | 0.02 chord |
| pressure coefficient, mean distance | 0.05 | 0.02 |
| wall friction | 10 % | 3 % |
| shock position | 0.03 chord | 0.01 chord |
| cavity length | 0.10 chord | |
| length of separated flow | 10 % | 3 % |
| drag of blunt bodies, frequency of shedding | 5 % | 2 % |
| order of accuracy | | at most 0.2 below the designed order |

## What is in a case
| File | Content |
|---|---|
| `README.md` | the report |
| `case.toml` | the same for a program: conditions, source, every compared quantity with its limit, the verdict |
| `setup/` | the section's coordinates, the settings, how to run it again |
| `reference/` | the measured or exact values as small tables, and `SOURCES.md` with citation, page, figure and address. Reports and papers of others are not copied here |
| `results/` | our values and the figures |

The result tables, the verdicts and the list above are computed from the data files, not typed:

```
julia --startup-file=no Validation/tools/validation.jl check                     every case is complete and its table follows from its data
julia --startup-file=no Validation/tools/validation.jl show low_speed/nlf0416_re4m     one comparison point by point
julia --startup-file=no Validation/tools/validation.jl write                     writes tables and list again after a change
julia --project=third_party/JXfoil Validation/tools/figures.jl low_speed/nlf0416_re4m    draws the figures again
```

`tuned` in `case.toml` says whether anything in our calculation was chosen with the help of the very reference it is compared with.

Results that belong to papers not yet published are not here.
