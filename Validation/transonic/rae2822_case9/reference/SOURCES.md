# Sources

**Cook, P. H., McDonald, M. A., Firmin, M. C. P.: Aerofoil RAE 2822 - Pressure Distributions, and Boundary Layer and Wake Measurements.** In: Experimental Data Base for Computer Program Assessment, AGARD Advisory Report 138, May 1979, paper A6. Free at <https://apps.dtic.mil/sti/tr/pdf/ADA073982.pdf>.

| File | From | How |
|---|---|---|
| `loads.csv`, columns cn, cm, cd | table 6.2, page A6-10, line of Case 9 | read from the page image on 1 January 2027 |
| `loads.csv`, columns shock, suction | computed from `pressures.csv` | the shock is the place where the upper pressure rises through the sonic value at Mach 0.734, the taps joined by straight lines. The two taps around it are 0.025 of the chord apart |
| `loads.csv`, columns cn_corrected, cm_corrected | page A6-6, item 6.2.1 | the normal force times 1 - (pi/2) k and the moment plus (pi/8) k times the normal force, with k = 0.100 (c/h)^2 / (1 - M^2), c/h = 1/4, M = 0.730; the measured normal force put in for the lift. The constant 0.100 is printed for Mach 0.725, not for this case's Mach number. Item 6.3.4 says that the report's tables are without this correction |
| `pressures.csv` | table 6.7, page A6-20 (PDF page 199), all 102 taps | read from the page image |
| `../setup/rae2822.dat` | table 6.1 of the report, by way of <https://www.grc.nasa.gov/www/wind/valid/raetaf/geom.txt> | put in the order trailing edge, upper side, nose, lower side |

The conditions of the calculation, Mach 0.734 and 2.79 degrees, are for example in Wang and others, International Journal for Numerical Methods in Fluids, 2012, doi 10.1002/fld.3767, section 4.8 (<https://public.websites.umich.edu/~kfid/MYPUBS/Wang_etal_2012.pdf>). The report's own correction of the angle is on page A6-6, item 6.2.1, for a tunnel 4.0 chords wide between its slotted walls (page A6-5); with it we get 2.78 degrees. The report gives no correction of the Mach number; of the blockage it says "set to zero by selecting slot width" (item 6.2.2). Its setting errors are 0.01 degrees and 0.001 in Mach number.
The report is not in this folder; get it at the address above.
