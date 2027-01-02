# Sources

**Dimotakis, P. E., Gaebler, H. F., Hamaguchi, H. T., Lang, D. B., Shen, Y. T.: Two-dimensional NACA 66(MOD) hydrofoil High Speed Water Tunnel tests. GALCIT Report HSWT 1142, California Institute of Technology, 1987.** Free at <https://authors.library.caltech.edu/records/g98f0-2kd42>.

**Brockett, T.: Minimum Pressure Envelopes for Modified NACA-66 Sections with NACA a = 0.8 Camber and BuShips Type I and Type II Sections. DTMB Report 1780, February 1966.** Free at <https://dome.mit.edu/handle/1721.3/49032>.

**Shen, Y. T.: Cavitation-Free Buckets of YS-920 and NACA 66 (MOD) Foil Sections. DTNSRDC/SPD-1049-01, July 1982.**

| File | From | How |
|---|---|---|
| `without_vapour.csv` | HSWT 1142, summary sheets, PDF pages 54 and 55, runs 156, 155, 144, 143, 128, 120 | printed numbers |
| `edge.csv` | the same, run 144 | the one measured point, repeated for our four calculations |
| `sheets.csv` | the same, runs 130, 132, 134; lengths from the pressure tables of these runs | the two taps between which the pressure leaves the vapour pressure; the middle is ours |
| `breathing_lift.csv` | the same, run 132 | the mean lift, drawn across the figure |
| `../setup/naca66mod_9pc.dat` | thickness and camber from Brockett's tables 1 and 3, 9 % thick and 2 % cambered after Shen 1982 | trailing edge closed to a sharp one |
| `../setup/naca66mod_9pc_cut_edge.dat` | the same | with the tabulated trailing edge, 0.6 % of the chord thick |

- Run 143 (3 degrees, Re 3.07 million) gives a drag of 0.0095, run 144 (Re 1.53 million) 0.0135. The step is larger than friction explains; we use both as printed.
- The report does not say where in the test section the reference pressure was taken, and mentions no correction for the walls.
