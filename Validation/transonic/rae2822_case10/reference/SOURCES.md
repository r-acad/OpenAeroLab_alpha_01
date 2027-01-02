# Sources

**Cook, P. H., McDonald, M. A., Firmin, M. C. P.: Aerofoil RAE 2822 - Pressure Distributions, and Boundary Layer and Wake Measurements.** In: Experimental Data Base for Computer Program Assessment, AGARD Advisory Report 138, May 1979, paper A6. Free at <https://apps.dtic.mil/sti/tr/pdf/ADA073982.pdf>.

| File | From | How |
|---|---|---|
| `loads.csv`, columns cn, cm, cd | table 6.2, page A6-10, line of Case 10 | read from the page image on 1 January 2027 |
| `loads.csv`, columns shock, suction | computed from `pressures.csv` | the shock is the place where the upper pressure rises through the sonic value at Mach 0.754, the taps joined by straight lines |
| `tunnel_mach.csv` | the same, with the sonic value at Mach 0.750 | for the run that decides |
| `tunnel_mach.csv`, columns cn_corrected, cm_corrected | page A6-6, item 6.2.1 | the normal force times 1 - (pi/2) k and the moment plus (pi/8) k times the normal force, with k = 0.100 (c/h)^2 / (1 - M^2), c/h = 1/4, M = 0.750; the measured normal force put in for the lift. The constant 0.100 is printed for Mach 0.725, not for this case's Mach number. Item 6.3.4 says that the report's tables are without this correction |
| `pressures.csv` | table 6.7, page A6-21 (PDF page 200) | transcribed earlier, compared with the page image on 1 January 2027. Two taps marked as dead are left out |
| `../setup/rae2822.dat` | table 6.1 of the report, by way of <https://www.grc.nasa.gov/www/wind/valid/raetaf/geom.txt> | put in the order trailing edge, upper side, nose, lower side |

**The conditions of the calculation.** The angle 2.81 degrees follows from the report's own correction for the tunnel walls (page A6-6, item 6.2.1, for a tunnel 4.0 chords wide between its slotted walls, page A6-5), which turns the 3.19 degrees of the tunnel into 2.81. For the Mach number the report gives no correction; of the blockage it says "set to zero by selecting slot width" (item 6.2.2). So the run at the tunnel's own 0.750 decides. Later users commonly compute Cases 6 and 9 at a Mach number 0.004 above the tunnel's. For 0.754 in this case we found no source; that run is for information.
The report is not in this folder; get it at the address above.
