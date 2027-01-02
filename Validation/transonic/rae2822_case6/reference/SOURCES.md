# Sources

**Cook, P. H., McDonald, M. A., Firmin, M. C. P.: Aerofoil RAE 2822 - Pressure Distributions, and Boundary Layer and Wake Measurements.** In: Experimental Data Base for Computer Program Assessment, AGARD Advisory Report 138, May 1979, paper A6. Free at <https://apps.dtic.mil/sti/tr/pdf/ADA073982.pdf>.

| File | From | How |
|---|---|---|
| `loads.csv`, columns cn, cm, cd | table 6.2, page A6-10, line of Case 6 | read from the page image on 1 January 2027 |
| `loads.csv`, columns shock, suction | computed from `pressures.csv` | the shock is the place where the upper pressure rises through the sonic value, the taps joined by straight lines. The two taps around it are 0.025 of the chord apart |
| `loads.csv`, columns cn_corrected, cm_corrected | page A6-6, item 6.2.1 | the normal force times 1 - (pi/2) k and the moment plus (pi/8) k times the normal force, with k = 0.100 (c/h)^2 / (1 - M^2), c/h = 1/4, M = 0.725; the measured normal force put in for the lift. The constant 0.100 is printed for Mach 0.725, the tunnel's Mach number in this case. Item 6.3.4 says that the report's tables are without this correction |
| `pressures.csv` | <https://www.grc.nasa.gov/www/wind/valid/raetaf/raetaf04/cp.exp.gen>, the file of Case 6 in NASA's NPARC validation archive | its second column is minus the pressure coefficient; the sign is turned here. **One value is corrected:** for the tap at x = 0.0002 of the upper side the file, read this way, gives -0.4219, the report +0.4219 (table 6.7, page A6-17, PDF page 196); the p/H of 0.8142 printed beside it gives the same at Mach 0.725 |
| `../setup/rae2822.dat` | table 6.1 of the report, by way of <https://www.grc.nasa.gov/www/wind/valid/raetaf/geom.txt> | put in the order trailing edge, upper side, nose, lower side |

The conditions of the calculation, Mach 0.729 and 2.31 degrees, are those printed in NASA's pressure file. The report's own formula for the influence of the walls is on page A6-6, item 6.2.1; the tunnel is 4.0 chords wide between its slotted walls (page A6-5). The report gives no correction of the Mach number; of the blockage it says "set to zero by selecting slot width" (item 6.2.2).
The report is not in this folder; get it at the address above.
