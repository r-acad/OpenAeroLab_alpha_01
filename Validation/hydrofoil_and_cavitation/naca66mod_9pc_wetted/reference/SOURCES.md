# Sources

**Dimotakis, P. E., Gaebler, H. F., Hamaguchi, H. T., Lang, D. B., Shen, Y. T.: Two-dimensional NACA 66(MOD) hydrofoil High Speed Water Tunnel tests. GALCIT Report HSWT 1142, California Institute of Technology, 1987.** Free at <https://authors.library.caltech.edu/records/g98f0-2kd42>.

**Baloga, P.: Water Tunnel Tests on NACA-66 (Modified) and YS-920 Foil Sections With and Without Surface Roughness. GALCIT Report HSWT 1139, California Institute of Technology, 4 May 1982.** The earlier test of the same model. Free at <https://authors.library.caltech.edu/records/1z4ts-81b35>.

**Brockett, T.: Minimum Pressure Envelopes for Modified NACA-66 Sections with NACA a = 0.8 Camber and BuShips Type I and Type II Sections. DTMB Report 1780, February 1966.** Free at <https://dome.mit.edu/handle/1721.3/49032>.

**Shen, Y. T.: Cavitation-Free Buckets of YS-920 and NACA 66 (MOD) Foil Sections. DTNSRDC/SPD-1049-01, July 1982.**

| File | From | How |
|---|---|---|
| `pressure.csv` | HSWT 1142, appendix B.1: run 128 (PDF pages 93-97), runs 135 and 198 | printed numbers, read from the page images in September 2026 |
| `loads.csv` | HSWT 1142, summary sheets, PDF page 55 | printed numbers |
| `loads_other_angles.csv` | HSWT 1139, table III, PDF pages 39 to 48; HSWT 1142, summary sheets, PDF pages 54, 55, 234 and 235 | printed numbers, every run without vapour or at first vapour; the Reynolds numbers are worked out |
| `../setup/naca66mod_9pc.dat` | thickness and camber from Brockett's tables 1 and 3, 9 % thick and 2 % cambered after Shen 1982 | the thin trailing edge (0.6 % of the chord) was closed to a sharp one |

- Run 135 (rough nose, no vapour) and run 198 (smooth nose, no vapour) stand in the same appendix; their loads are in the same summary sheets, PDF page 55. The drag of run 135 lacks the correction for the mounting plate.
- The model had a chord of 6 inches (152 mm) and spanned the tunnel, 30 inches high. Its nose was roughened.
- Shen's report gives thickness and camber. That the camber line is the one called a = 0.8 is not printed for this model; it follows from Brockett's definition of the family.
- The report does not say where in the test section the reference pressure was taken, and mentions no correction for the walls. Forces hold a correction for the mounting plate.
- Accuracy of the pressure instrument: 0.03 psi, about 0.003 in the coefficient.
- Accuracy of the drag as the reports state it, turned into the coefficient: 0.5 lb or 0.0008 at 50 feet a second in 1982, 0.1 lb or 0.0003 at 39 feet a second in 1987. The two tests differ by more.
- Grains on the nose in 1982: glass spheres of 0.004 inch (0.00067 of the chord), glued over the first 1.5 % of the chord on both sides. Our notes on the report of 1987 hold no description of its grains.
- The wind tunnel used for the drag of grains: see [that case](../../../panel_method/naca66209_langley_panel/reference/SOURCES.md).
- The reports themselves are not in the public folder.
