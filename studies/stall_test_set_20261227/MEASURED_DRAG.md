# Measured drag of the test set: how it was read
Read 28 December 2026, blind: no calculated drag, no file under `results` or `review`, no solver log was opened. Data: `measured_drag.csv`, 99 points.

**Method.** The scanned pages were taken at their own resolution (300 dots per inch). Straight lines were fitted to the grid lines, the centre of each symbol was found by matching its outline, and each centre was checked by eye on an enlarged picture. Drawn curves were not read. The angle of each polar point comes from the symbol of the same lift on the lift curve.

| section | source, Re | points | cl range | reading uncertainty cl, cd | check |
|---|---|---|---|---|---|
| NLF(1)-0416 | NASA TP-1861 fig. 11(d), 4.0e6, M 0.10 | 14 | 0.57 to 1.77 | 0.005, 0.00005 | 6 points read again by eye: within 0.004, 0.00003; lift curve within 0.004 |
| NACA 4412 | TR 824 p. 141, circles, 3.0e6 | 6 | 0.59 to 1.43 | 0.005, 0.0001 | all read again by eye: within 0.002, 0.00002; lift curve within 0.008 (3 points) |
| NACA 0012 | TM 4074 tables VII, IX, XI, XIII, 5.95e6 or 6.00e6, M 0.15 | 37 | 0.64 to 1.63 | none (tables) | every row agrees with its printed lift-drag ratio |
| S814 | SR-440-6919 fig. 12(c), 1.5e6, M 0.10 | 18 | 0.64 to 1.32 | 0.003, 0.00004 | all read again in fig. 13(c): within 0.002, 0.00004; text gives cd 0.0097 at cl 0.6 and largest lift 1.32 |
| S805 | SR-440-6917 fig. 15(c), above cl 1.0 fig. 17(c), 1.0e6 | 15 | 0.48 to 1.14 | 0.004, 0.00007 | 12 read again in fig. 17(c): within 0.004, 0.00007 |
| NACA 63(3)-618 | Alber et al. 2022 fig. 8(a), about 1.5e6 | 9 | 0.70 to 1.42 | 0.0013, 0.00005 | extraction of 28 October from the preprint; 6 lift-drag ratios, 3 drags and 2 lifts read again in the published figure agree |

All Reynolds numbers are as asked. For the S814 and S805 the lift was corrected by up to 0.004 with the 0.1 tick marks of the axis.

**How it was measured.** Drag is from a wake rake or wake survey in all six, never a balance. Lift is from surface pressures, except the NACA 4412 (pressures on tunnel floor and ceiling) and the 63(3)-618 (balance). All six are corrected for the tunnel walls: up to 3 % (NLF), about 2 % (NACA 0012).

**NACA 0012, largest lift and stall** (alpha: cl, tables, Re 6e6)
| grit | largest lift | 14 to 20° |
|---|---|---|
| 80 | 1.6116 at 17.13° | 14.22: 1.4365, 15.26: 1.5129, 16.30: 1.5739, 17.13: 1.6116, 18.02: 0.9967, 19.08: 1.1358 |
| 120 | 1.6347 at 17.24° | 14.30: 1.4571, 15.27: 1.5280, 16.16: 1.5838, 17.24: 1.6347, 18.18: 1.1886, 19.25: 1.1888 |
| 180 | 1.6219 at 17.13° | 14.08: 1.4316, 15.24: 1.5169, 16.33: 1.5855, 17.13: 1.6219, 18.21: 1.0104, 19.27: 1.0664 |
| 60-W | 1.2169 at 14.02° | 14.02: 1.2169, 15.06: 0.9470, 16.16: 0.8884 (last point) |

No table goes to 20°. The drag after the stall (0.19 to 0.43) is left out of the data file.

**Doubts**
- NLF(1)-0416: fig. 19(b) shows what seems to be a second smooth run at the same Reynolds number. Its cd differs by up to 0.0002 up to cl 1.6, then by +0.0004 (cl 1.68), 0.0000 (1.74) and +0.0007 (1.77). This is a better measure of the uncertainty than the reading. The report also leaves out a correction for the rake tubes that would raise cd by up to 2 %.
- NACA 4412: only six points, with a wide gap between cl 1.03 and 1.17, where the drag rises steeply (0.0086 to 0.0125). Interpolation there is weak. Angles are empty for the three lowest points, because symbols of other Reynolds numbers cover the circles on the lift curve.
- NACA 0012: the title of table IX says "80-W", but the text lists plain No. 80 strips and the values are close to those of the other strips; taken as strips. 60-W is grit wrapped around the nose: about twice the drag at high lift, use it apart. The report says that the tunnel's turbulence was unknown and probably raised.
- S814: at cl 1.311 two symbols lie almost on top of each other (a repeated point); one value is given for both.
- S805: fig. 15(c) ends at cd 0.015, so the three highest points are from the coarser fig. 17(c). The last one touches a symbol of the other series and lies 0.010 below the lift curve. At high angles the wake was wider than the rake and the drag was extrapolated; the report does not say from which angle.
- NACA 63(3)-618: the paper calls the drag valid only up to the stall at 10.5°. The stream turbulence is "less than 0.3 %", against 0.02 to 0.04 % at Delft (S814, S805), which matters for natural transition.

The whole Ladson report (97 pages) is saved as `NASA_TM4074_Ladson_1988_whole.pdf` beside the old copy, which was not touched. Scripts and pictures: `TEMP_DELETEABLE/drag_reading` (may be deleted).

## Second reading: tripped drag and transition

Read on 28 December 2026, again without sight of any calculation. Data: `measured_drag_tripped.csv` (58 points) and `measured_transition.csv` (112 points). Same method as above. Three points of each figure were read a second time by eye on new enlarged crops (transition figures: within 0.002 in cl or 0.01°, 0.001 in x/c). In fig. 9(d) of TP-1861 the open and the solid symbols were read separately instead: within 0.002 in cl.

**Tripped polars**

| section | source, Re | points, cl | trip (x/c) | uncertainty (cl, cd) | check: polar against lift curve; second reading |
|---|---|---|---|---|---|
| NLF(1)-0416 | TP-1861 fig. 19(b), 4.0e6 | 15, 0.42 to 1.78 | 0.075 upper and lower; grains on 3-mm strips, sized for each Re, size not given (p. 9) | 0.005, 0.0001 | within 0.007; 0.002, 0.00001 |
| NACA 4412 | TR 824 p. 141, **6.0e6** | 6, 0.38 to 1.29 | no strip: 0.011-inch (0.28 mm) carborundum grains from the leading edge over a surface length of 0.08c, both surfaces, 5 to 10 % of the area covered (p. 24) | 0.01, 0.0001 | within 0.008, one point 0.017; centres found in three ways, up to 0.009 apart in cl |
| S814, fixed | SR-440-6919 fig. 13(c), 1.5e6 | 9, 0.46 to 1.19 | 0.02 upper, grit 90 (0.178 mm); 0.10 lower, grit 46 (0.419 mm); 3-mm strips (p. 7, table 4) | 0.003, 0.00004 | within 0.002; 0.001, 0.00001 |
| S814, rough | same, fig. 14(b), 1.5e6 | 8, 0.41 to 1.01 | tape 51 mm wide centred at 0.02 upper and 0.10 lower, grains of 0.38 to 0.64 mm (p. 7) | 0.003, 0.00004 | within 0.004; 0.001, 0.00001 |
| S805 | SR-440-6917 fig. 17(c), 1.0e6 | 9, 0.45 to 1.14 | 0.02 upper, grit 80/90 (0.194 mm); 0.05 lower, grit 46/54 (0.385 mm); 3-mm strips (p. 7, table 4) | 0.004, 0.00007 | within 0.004; 0.001, 0.00001 |
| NACA 63(3)-618 | Alber et al. 2022 fig. 8(c), about 1.5e6 | 11, 0.40 to 1.32 | zig-zag tape 0.4 mm high, 12 mm wide, 60°, at 0.05 upper and 0.10 lower (p. 948) | 0.0013, 0.00005 | extraction of 28 October; 6 drags and 4 lifts read again in the published figure agree; table 6 agrees (1.32, lift-drag ratio 60) |

The largest lift itself has no drag in four series: S814 fixed 1.22 at 10.2°, S805 1.17 at 11.2°, NACA 4412 1.38 at 13.1°, 63(3)-618 1.39 at 16.5° (the paper calls 1.32 at 10.5° the largest).

**Transition, smooth surface**

| section | source, Re | points upper, lower | how it was detected |
|---|---|---|---|
| NLF(1)-0416 | TP-1861 fig. 9(d), 4.0e6 | 16, 15 | microphone connected to the pressure orifices one after the other; turbulent flow is louder (p. 9). The file gives the last laminar and the first turbulent orifice, always neighbours, x from table II |
| S814 | SR-440-6919 fig. 10(c), 1.5e6 | 18, 9 | infrared pictures (p. 8); one location per point, so both columns hold the same value |
| S805 | SR-440-6917 fig. 13(c), 1.0e6 | 25, 29 | probe with a microphone moved slowly along the surface near midspan (p. 7). Symbols: sudden onset, one location. Bars (11): from the first turbulent bursts to the point where single bursts can no longer be told apart (p. 9) |

For the S814 and S805 both reports say that with a laminar separation bubble the location is the **turbulent reattachment**, not the laminar separation. Compare it with the end of a computed bubble.

**Stream turbulence as stated.** No report gives a frequency range.
- S814 (p. 6) and S805 (p. 5), Delft: 0.02 % at 10 m/s to 0.04 % at 60 m/s.
- NACA 4412, TR 824 (p. 54), Langley low-turbulence tunnels: "only a few hundredths of 1 percent".
- NLF(1)-0416, TP-1861 (pp. 7 and 8), Langley low-turbulence pressure tunnel: no level given. Above Re 4.0e6 the tunnel noise was too high for the microphone (p. 9).
- NACA 63(3)-618, Alber (p. 951): "less than 0.3 %", an estimate with a Prandtl tube.
- NACA 0012, TM 4074 (p. 2): unknown at the time, "many indications that it had increased" (damaged heat exchanger, worn screens).

**Doubts**
- S814: the report warns (p. 9) that the grains had to be so large that they thicken the boundary layer, which lowers the lift and raises the drag abnormally. The rough series is stronger still. A computation with only the transition point fixed leaves this out.
- S805: the report warns (p. 10) that the fixed drag is probably too high, because the grains were taller than the boundary layer in most conditions. It also says that at Re 1.0e6 they were too small to force transition on the upper surface at low lift, without giving the limit. From 2 to 7° our points lie 0.04 to 0.08 in cl below the smooth curve, which suggests that transition was forced there (my inference).
- S814 fixed: three symbols overlap at 0° (cl about 0.36, cd 0.0139 to 0.0145). They are left out; their spread shows the repeatability.
- NACA 4412: the smooth polar in `measured_drag.csv` is at 3.0e6 and this one at 6.0e6, so do not subtract them. The symbols are hand-drawn triangles, read at their centroid. The angle at cl 0.594 is empty, because other symbols cover it.
- NLF(1)-0416: compare the fixed drag with the smooth run of the same fig. 19(b), which differs a little from fig. 11(d). That run (cl, cd): 0.566 0.00582, 0.684 0.00602, 0.790 0.00622, 0.903 0.00672, 1.013 0.00752, 1.121 0.00863, 1.226 0.00982, 1.327 0.01060, 1.423 0.01163, 1.517 0.01321, 1.601 0.01523, 1.676 0.01822, 1.736 0.02125, 1.764 0.02552. On the lift curve the two series overlap, so the angles are good to about 0.05°. Fig. 9(d) has no upper-surface points above cl 0.67; the report does not say why.
- S805: fig. 13 gives angles without wall correction. The lift was taken from fig. 15(c) at the same setting; four settings (−2.25, 6.25, 12.25 and 12.5°) have no lift symbol, so their lift was interpolated. Above 11° the lift curve is flat, so use the angle in the source column. The last lower-surface point is drawn at x/c 1.02, behind the trailing edge.
