# Sources

**Dimotakis, P. E., Gaebler, H. F., Hamaguchi, H. T., Lang, D. B., Shen, Y. T.: Two-dimensional NACA 66(MOD) hydrofoil High Speed Water Tunnel tests. GALCIT Report HSWT 1142, California Institute of Technology, 1987.** Free at <https://authors.library.caltech.edu/records/g98f0-2kd42>.

**Brockett, T.: Minimum Pressure Envelopes for Modified NACA-66 Sections with NACA a = 0.8 Camber and BuShips Type I and Type II Sections. DTMB Report 1780, February 1966.** Free at <https://dome.mit.edu/handle/1721.3/49032>.

**Shen, Y. T.: Cavitation-Free Buckets of YS-920 and NACA 66 (MOD) Foil Sections. DTNSRDC/SPD-1049-01, July 1982.**

| File | From | How |
|---|---|---|
| `pressure.csv` | HSWT 1142, appendix B.1: run 130 (PDF pages 103-104), run 128 (PDF pages 93-97) | printed numbers, read from the page images in September 2026; the cavity's plateau was checked against the cavitation number |
| `loads.csv` | HSWT 1142, summary sheet for the rough nose, PDF page 55, runs 128 to 132 and 134 | printed numbers |
| `../setup/naca66mod_9pc.dat` | thickness and camber from Brockett's tables 1 and 3, 9 % thick and 2 % cambered after Shen 1982 | the thin trailing edge (0.6 % of the chord) was closed to a sharp one |

- The model had a chord of 6 inches (152 mm) and spanned the tunnel, 30 inches high. Its nose was roughened.
- Shen's report gives thickness and camber. That the camber line is the one called a = 0.8 is not printed for this model; it follows from Brockett's definition of the family.
- The report does not say where in the test section the reference pressure was taken, and mentions no correction for the walls. Forces hold a correction for the mounting plate.
- Accuracy of the pressure instrument: 0.03 psi, about 0.003 in the coefficient.
- The reports themselves are not in the public folder.
