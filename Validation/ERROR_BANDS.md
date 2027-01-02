# How far our results lie from measurements

For each solver and quantity: the errors found on the sections that we compared with a wind tunnel or a water tunnel, and the range in which a section that nobody has compared yet will probably lie.

**How to read it.** An error is ours less measured, in per cent of the measured value (or the difference itself, in degrees or chords). "+7 to +24 %" for the largest lift means: if the solver says 1.60, a tunnel will probably measure between 1.60/1.24 = 1.29 and 1.60/1.07 = 1.50. A single angle can lie further off than its section's mean; the table gives the worst one.

**How it is made.** Each section counts once: its angles, Reynolds numbers and tunnels are averaged first. The range is the mean of the sections and their scatter, widened for the small number of sections (Student's distribution, one more value, 80 %). With fewer than five sections only the errors seen are given. The list of comparisons, and what was left out and why, is in [`error_bands.toml`](error_bands.toml); the numbers are computed from the data files of the pages by `validation.jl write`.

**What it does not say.** The sections were not drawn by lot: they are those for which good measurements were at hand, 6 to 25 % thick, mostly at Reynolds numbers of 1 to 6 million. Tunnels have errors too, and they are inside these numbers: two tunnels differ by up to 0.08 in lift on the [GA(W)-1](low_speed/gaw1_re2m/README.md) and by a tenth in the largest lift of the NACA 4412. A section far outside that set, a rough surface, or a flow that has not settled is not covered.

<!-- bands: written by tools/validation.jl, do not edit -->
### Low-speed solver

| Quantity | Setting | Sections compared | Errors of the sections | Mean | Worst single point | For a new section, four times in five |
|---|---|---:|---|---:|---:|---|
| lift, attached flow, same angle | predicted transition | 6 | -2 to +8 % | +3 % | +9 % | -3 to +9 % |
| lift, attached flow, same angle | turbulent from the nose | 2 | +1 to +12 % | +7 % | +21 % | too few to say |
| drag, attached flow, same lift | predicted transition, Ncrit 9 whatever the tunnel | 6 | -25 to -5 % | -15 % | -30 % | -27 to -3 % |
| drag, attached flow, same lift | predicted transition, Ncrit that suits the tunnel | 5 | -13 to -2 % | -8 % | -29 % | -14 to -1 % |
| drag, attached flow, same lift | turbulent from the nose | 1 | +2 % | +2 % | +12 % | too few to say |
| largest lift | predicted transition | 6 | +9 to +22 % | +16 % | +22 % | +7 to +24 % |
| largest lift | turbulent from the nose | 2 | -1 to +13 % | +6 % | +14 % | too few to say |
| largest lift | with the stall correction | 8 | -8 to +5 % | -3 % | -8 % | -9 to +3 % |
| angle of the largest lift | predicted transition | 6 | -1.2 to +4.5 degrees | +2.2 degrees | +4.5 degrees | -1.6 to +6.0 degrees |
| place of transition, same lift | predicted transition, Ncrit that suits the tunnel | 4 | -0.01 to +0.03 chord | 0 chord | +0.11 chord | too few to say |
| largest lift with a plain control turned down | default model | 2 | +9 to +16 % | +12 % | +16 % | too few to say |
| largest lift with a slotted flap, without or with a slat | turbulent from the noses | 2 | -4 to +1 % | -1 % | -7 % | too few to say |

### Transonic solver

| Quantity | Setting | Sections compared | Errors of the sections | Mean | Worst single point | For a new section, four times in five |
|---|---|---:|---|---:|---:|---|
| normal force, usual free-air conditions of the case | SST, turbulent behind the strip; each flow condition counts once | 3 | -6 to +2 % | -2 % | -6 % | too few to say |
| drag, usual free-air conditions of the case | SST, turbulent behind the strip; each flow condition counts once | 3 | -8 to +2 % | -2 % | -8 % | too few to say |
| place of the shock, upper side | SST, turbulent behind the strip; each flow condition counts once | 5 | -0.04 to +0.04 chord | +0.01 chord | +0.04 chord | -0.05 to +0.07 chord |

### Hydrofoil solver

| Quantity | Setting | Sections compared | Errors of the sections | Mean | Worst single point | For a new section, four times in five |
|---|---|---:|---|---:|---:|---|
| lift, no vapour, same angle | smooth surface, 4 to 6 degrees | 3 | +10 to +21 % | +14 % | +21 % | too few to say |
| drag, no vapour | smooth surface, 4 to 6 degrees | 3 | -44 to +11 % | -18 % | -44 % | too few to say |
| length of a steady vapour sheet | usual rates of the vapour model | 3 | -0.18 to +0.1 chord | -0.02 chord | -0.26 chord | too few to say |

### Panel method

| Quantity | Setting | Sections compared | Errors of the sections | Mean | Worst single point | For a new section, four times in five |
|---|---|---:|---|---:|---:|---|
| largest lift | thickness under 11 %, Reynolds number 3 to 6 million, smooth | 4 | +9 to +31 % | +19 % | +51 % | too few to say |
| largest lift | thickness 11 to 20 %, Reynolds number 2 to 6 million, smooth | 15 | -3 to +13 % | +4 % | +17 % | -3 to +12 % |
| largest lift | thickness over 20 %, Reynolds number 3 to 6 million, smooth | 6 | +3 to +23 % | +16 % | +23 % | +5 to +27 % |
| largest lift | Reynolds number 100 000 to 300 000 | 3 | -6 to +14 % | +4 % | +52 % | too few to say |
| smallest drag | Reynolds number 2 to 6 million, smooth | 23 | -26 to +6 % | -3 % | -37 % | -12 to +7 % |
| drag at middle and high lift | Reynolds number 2 to 6 million, smooth | 11 | -7 to +8 % | -2 % | +32 % | -7 to +4 % |
| drag, same lift | Reynolds number 100 000 to 300 000 | 3 | -3 to +1 % | -1 % | +29 % | too few to say |

**Test of the ranges:** each section was left out in turn and looked for in the range made from the others. It lay inside in 71 of 87 cases (82 %; 80 % is what the ranges are made for).

### What each row rests on

**Low-speed solver, lift, attached flow, same angle; predicted transition.** NACA 0012 -2.2 ([page](low_speed/naca0012_re2_9m_npl/README.md), [page](low_speed/naca0012_free_transition_ladson/README.md)); S805 -1.0 ([page](low_speed/s805_re1m/README.md)); NACA 63(3)-618 +3.1 ([page](low_speed/naca633618_re1_5m/README.md)); S814 +3.7 ([page](low_speed/s814_re1_5m/README.md)); NLF(1)-0416 +4.9 ([page](low_speed/nlf0416_re4m_stall/README.md)); NACA 4412 +7.9 ([page](low_speed/naca4412_re3m/README.md)).

Left out: NLF(1)-0416 from -3 to 13 degrees: the same tunnel and section as the row used, and near zero lift a per cent means nothing.

**Low-speed solver, lift, attached flow, same angle; turbulent from the nose.** NACA 0012 +1.4 ([page](low_speed/naca0012_re6m_tripped/README.md)); GA(W)-1 +11.8 ([page](low_speed/gaw1_re2m/README.md)).

**Low-speed solver, drag, attached flow, same lift; predicted transition, Ncrit 9 whatever the tunnel.** NACA 4412 -24.5 ([page](low_speed/naca4412_re3m/README.md)); NACA 63(3)-618 -24.1 ([page](low_speed/naca633618_re1_5m/README.md)); S814 -12.6 ([page](low_speed/s814_re1_5m/README.md)); NACA 0012 -12.5 ([page](low_speed/naca0012_free_transition_ladson/README.md)); NLF(1)-0416 -11.6 ([page](low_speed/nlf0416_re4m_stall/README.md)); S805 -5.0 ([page](low_speed/s805_re1m/README.md)).

**Low-speed solver, drag, attached flow, same lift; predicted transition, Ncrit that suits the tunnel.** S814 -12.6 ([page](low_speed/s814_re1_5m/README.md)); NACA 0012 -9.1 ([page](low_speed/naca0012_free_transition_ladson/README.md), [page](low_speed/naca0012_re2_9m_npl/README.md)); NACA 63(3)-618 -8.9 ([page](low_speed/naca633618_re1_5m/README.md)); S805 -5.0 ([page](low_speed/s805_re1m/README.md)); NLF(1)-0416 -2.0 ([page](low_speed/nlf0416_re4m_stall/README.md)).

Left out: NACA 4412 with Ncrit 5: this Ncrit was chosen from the measured drag itself.

**Low-speed solver, drag, attached flow, same lift; turbulent from the nose.** NACA 0012 +2.0 ([page](low_speed/naca0012_re6m_tripped/README.md)).

Left out: the smooth NACA 0012 computed turbulent from the nose: the tunnel's flow was laminar over a good part of the chord.

**Low-speed solver, largest lift; predicted transition.** NLF(1)-0416 +8.9 ([page](low_speed/nlf0416_re4m_stall/README.md)); NACA 63(3)-618 +12.3 ([page](low_speed/naca633618_re1_5m/README.md)); S805 +14.4 ([page](low_speed/s805_re1m/README.md)); NACA 65(2)-415 at least +14.4 ([page](controls_and_flaps/naca65415_flap25_smooth/README.md)); NACA 4412 +21.5 ([page](low_speed/naca4412_re3m/README.md)); S814 +22.0 ([page](low_speed/s814_re1_5m/README.md)).

Left out: NACA 0009 (+48 %): its page calls this measurement a poor judge: 0.92 upwards and 1.10 downwards on a symmetric section. Against a better tunnel it is still 9 % or more too high; NACA 65(2)-415 with a rough nose (+28 %): the solver does not know the roughness of a wall.

**Low-speed solver, largest lift; turbulent from the nose.** NACA 0012 -1.1 ([page](low_speed/naca0012_re6m_tripped/README.md)); GA(W)-1 +12.9 ([page](low_speed/gaw1_re2m/README.md)).

Left out: NACA 0012, laminar up to the grit (+11 %): another setting: the place of transition was given by hand.

**Low-speed solver, largest lift; with the stall correction.** GA(W)-1 -7.6 ([page](low_speed/gaw1_re2m/README.md)); NACA 63(3)-618 -7.3 ([page](low_speed/naca633618_re1_5m/README.md)); NLF(1)-0416 -4.7 ([page](low_speed/nlf0416_re4m_stall/README.md)); S814 -2.6 ([page](low_speed/s814_re1_5m/README.md)); S805 -1.6 ([page](low_speed/s805_re1m/README.md)); NACA 4412 -0.9 ([page](low_speed/naca4412_re3m/README.md)); NACA 65(2)-415 -0.6 ([page](controls_and_flaps/naca65415_flap25_smooth/README.md)); NACA 0012 +4.7 ([page](low_speed/naca0012_re6m_tripped/README.md)).

Left out: NACA 0009 (+27 %): its page calls this measurement a poor judge; NACA 65(2)-415 with a rough nose (+9 %): the solver does not know the roughness of a wall.

**Low-speed solver, angle of the largest lift; predicted transition.** S805 -1.2 ([page](low_speed/s805_re1m/README.md)); NACA 65(2)-415 at least 0 ([page](controls_and_flaps/naca65415_flap25_smooth/README.md)); NLF(1)-0416 +1.75 ([page](low_speed/nlf0416_re4m_stall/README.md)); NACA 4412 +3.85 ([page](low_speed/naca4412_re3m/README.md)); S814 +4.24 ([page](low_speed/s814_re1_5m/README.md)); NACA 63(3)-618 +4.51 ([page](low_speed/naca633618_re1_5m/README.md)).

**Low-speed solver, place of transition, same lift; predicted transition, Ncrit that suits the tunnel.** S805 -0.009 ([page](low_speed/s805_re1m/README.md)); NLF(1)-0416 -0.008 ([page](low_speed/nlf0416_re4m/README.md), [page](low_speed/nlf0416_re1m_transition/README.md)); S814 -0.001 ([page](low_speed/s814_re1_5m/README.md)); NACA 0012 +0.025 ([page](low_speed/naca0012_re2_9m_npl/README.md)).

Left out: the upper sides of NLF(1)-0416 and NACA 0012: the Ncrit of these tunnels was chosen from them.

**Low-speed solver, largest lift with a plain control turned down; default model.** GA(W)-1 +8.6 ([page](controls_and_flaps/gaw1_aileron20/README.md)); NACA 65(2)-415 at least +15.7 ([page](controls_and_flaps/naca65415_flap25_smooth/README.md)).

Left out: NACA 0009 (+41 %): its page calls this measurement a poor judge; NACA 65(2)-415 with a rough nose (+25 to +30 %): the solver does not know the roughness of a wall.

**Low-speed solver, largest lift with a slotted flap, without or with a slat; turbulent from the noses.** 30P-30N -3.8 ([page](controls_and_flaps/30p30n_lift/README.md)); GA(W)-1 at least +1.5 ([page](controls_and_flaps/gaw1_fowler29/README.md), [page](controls_and_flaps/gaw1_fowler29_second_tunnel/README.md)).

Left out: GA(W)-1 with a slat at Reynolds number 0.62 million (+9 to +21 %): another Reynolds number and the slat's gain overrated by a third to a half; see its page.

**Transonic solver, normal force, usual free-air conditions of the case; SST, turbulent behind the strip; each flow condition counts once.** RAE 2822 Case 6 -5.8 ([page](transonic/rae2822_case6/README.md)); RAE 2822 Case 9 -1.7 ([page](transonic/rae2822_case9/README.md)); RAE 2822 Case 10 +1.8 ([page](transonic/rae2822_case10/README.md)).

**Transonic solver, drag, usual free-air conditions of the case; SST, turbulent behind the strip; each flow condition counts once.** RAE 2822 Case 6 -7.6 ([page](transonic/rae2822_case6/README.md)); RAE 2822 Case 10 -0.2 ([page](transonic/rae2822_case10/README.md)); RAE 2822 Case 9 +2.3 ([page](transonic/rae2822_case9/README.md)).

**Transonic solver, place of the shock, upper side; SST, turbulent behind the strip; each flow condition counts once.** RAE 2822 Case 6 -0.041 ([page](transonic/rae2822_case6/README.md)); RAE 2822 Case 9 -0.017 ([page](transonic/rae2822_case9/README.md)); RAE 2822 Case 10 +0.015 ([page](transonic/rae2822_case10/README.md)); OAT15A 3.0 degrees +0.036 ([page](transonic/oat15a_mean_pressures/README.md)); OAT15A 2.5 degrees +0.044 ([page](transonic/oat15a_mean_pressures/README.md)).

Left out: the explicit method (Case 9, OAT15A): its equations were not settled.

**Hydrofoil solver, lift, no vapour, same angle; smooth surface, 4 to 6 degrees.** NACA 66-209, wind tunnel +9.7 ([page](hydrofoil_and_cavitation/naca66209_langley_free_transition/README.md)); NACA 66(MOD) 9 %, water +11.8 ([page](hydrofoil_and_cavitation/naca66mod_9pc_wetted/README.md)); NACA 66(mod)-312, water +21.0 ([page](hydrofoil_and_cavitation/naca66mod312_wetted/README.md)).

Left out: the 9 % section with its rough nose (+5 %): the solver does not know the roughness of a wall.

**Hydrofoil solver, drag, no vapour; smooth surface, 4 to 6 degrees.** NACA 66(mod)-312, water -44.4 ([page](hydrofoil_and_cavitation/naca66mod312_wetted/README.md)); NACA 66(MOD) 9 %, water -20.2 ([page](hydrofoil_and_cavitation/naca66mod_9pc_wetted/README.md)); NACA 66-209, wind tunnel +11.1 ([page](hydrofoil_and_cavitation/naca66209_langley_free_transition/README.md)).

Left out: the 9 % section with its rough nose (-28 %): the solver does not know the roughness of a wall.

**Hydrofoil solver, length of a steady vapour sheet; usual rates of the vapour model.** Clark-Y 11.7 % -0.178 ([page](hydrofoil_and_cavitation/clarky_cavity_length/README.md)); NACA 66(MOD) 9 % +0.007 ([page](hydrofoil_and_cavitation/naca66mod_9pc_sheet/README.md)); NACA 66(mod)-312 +0.103 ([page](hydrofoil_and_cavitation/naca66mod312_sheet/README.md)).

Left out: four longer sheets of the Clark-Y: ours do not settle there, so there is no length to compare: the true error is larger than this table says.

**Panel method, largest lift; thickness under 11 %, Reynolds number 3 to 6 million, smooth.** NACA 1410 +8.8 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 0009 +18.8 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 1408 +19.1 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 0006 +31.1 ([page](panel_method/largest_lift_ten_more_sections/README.md)).

**Panel method, largest lift; thickness 11 to 20 %, Reynolds number 2 to 6 million, smooth.** NACA 23012 -3.1 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 65(2)-415 -1.6 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 64(1)-212 -1.2 ([page](panel_method/largest_lift_ten_more_sections/README.md)); GA(W)-1 -0.6 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 0012 -0.1 ([page](panel_method/naca0012_ladson_panel/README.md)); NACA 64(2)-415 +0.1 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 1412 +2.3 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 2412 +3.5 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 23015 +4.5 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 2415 +7.2 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 4418 +8.9 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 63(3)-418 +10.4 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 4415 +11.0 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 2418 +11.6 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 23018 +12.7 ([page](panel_method/largest_lift_twelve_sections/README.md)).

Left out: seven sections, among them NLF(1)-0416 and NACA 4412: the equations were chosen with them.

**Panel method, largest lift; thickness over 20 %, Reynolds number 3 to 6 million, smooth.** DU 91-W2-250 +2.7 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 4421 +15.5 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 2424 +16.2 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 23021 +19.2 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 4424 +20.0 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 23024 +22.8 ([page](panel_method/largest_lift_ten_more_sections/README.md)).

**Panel method, largest lift; Reynolds number 100 000 to 300 000.** FX 63-137 -6.1 ([page](panel_method/low_reynolds_three_sections/README.md)); SD7037 +5.2 ([page](panel_method/low_reynolds_three_sections/README.md)); E387 +14.2 ([page](panel_method/low_reynolds_three_sections/README.md)).

**Panel method, smallest drag; Reynolds number 2 to 6 million, smooth.** GA(W)-1 -26.0 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 0006 -11.7 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 0009 -8.7 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 1408 -7.8 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 2412 -7.7 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 23012 -6.7 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 2415 -6.6 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 1410 -5.2 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 1412 -3.4 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 4415 -3.0 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 64(2)-415 -1.7 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 23018 -0.2 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 23021 +0.7 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 64(1)-212 +0.8 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 2424 +1.2 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 2418 +1.7 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 23015 +1.9 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 4418 +2.0 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 63(3)-418 +2.5 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 23024 +3.2 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 4421 +3.3 ([page](panel_method/largest_lift_twelve_sections/README.md)); NACA 4424 +4.6 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 65(2)-415 +6.5 ([page](panel_method/largest_lift_ten_more_sections/README.md)).

**Panel method, drag at middle and high lift; Reynolds number 2 to 6 million, smooth.** NACA 2424 -7.0 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 23024 -4.9 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 64(2)-415 -3.7 ([page](panel_method/largest_lift_ten_more_sections/README.md)); GA(W)-1 -3.6 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 63(3)-418 -2.2 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 1408 -1.4 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 4424 -1.1 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 0006 -0.9 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 1410 -0.5 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 64(1)-212 +1.0 ([page](panel_method/largest_lift_ten_more_sections/README.md)); NACA 65(2)-415 +7.6 ([page](panel_method/largest_lift_ten_more_sections/README.md)).

**Panel method, drag, same lift; Reynolds number 100 000 to 300 000.** E387 -3.3 ([page](panel_method/low_reynolds_three_sections/README.md)); SD7037 +0.4 ([page](panel_method/low_reynolds_three_sections/README.md)); FX 63-137 +1.3 ([page](panel_method/low_reynolds_three_sections/README.md)).

<!-- end of bands -->
