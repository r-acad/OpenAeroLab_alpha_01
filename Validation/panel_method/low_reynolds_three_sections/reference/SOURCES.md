# Sources

**Selig, M. S., Guglielmo, J. J., Broeren, A. P. and Giguere, P.: Summary of Low-Speed Airfoil Data, volume 1. SoarTech Publications, Virginia Beach, 1995, ISBN 0-9646747-1-8.** Book and tables free at <https://m-selig.ae.illinois.edu/pd.html>.

**The measured values here were produced under the UIUC Low-Speed Airfoil Test program.** The data are copyrighted by the University of Illinois group and may be freely copied and used; whoever passes the data on must add their licence, copyright notice and manifesto. All three lie in `licence/` and hold for `drag.csv` and `largest_lift.csv`. Only the values needed for this comparison are stored here; the complete tables are free for everybody at the address above.

| File | From | How |
|---|---|---|
| `drag.csv`, `cl` and `cd` | tables `E387A.DRG`, `FX63137B.DRG`, `SD7037B.DRG`, version Q01.00 of December 1997 | copied from the tables, 63 points |
| `drag.csv`, `cl_1995` and `cd_1995` | appendix B of the book, the same points: runs 211, 555, 213, 215 (E387), 154, 511 (FX 63-137), 100, 98, 96 (SD7037) | read on 1 January 2027 before any calculation |
| `largest_lift.csv`, `largest_lift` | tables `E387A.LFT`, `FX63137B.LFT`, `SD7037B.LFT`, the same version | the highest value with the angle rising |
| `largest_lift.csv`, `last_point_of_drag_run` | appendix B of the book | the last or highest point of each drag run; the runs end near the stall, mostly before the top |

The university's note to the data of 1997 says that the first version is obsolete, that the evaluation was improved, and that all quantities changed a little. At our 63 points the drag fell by 8 % on average and the lift changed by less than 1 %.

Uncertainty as stated in section 2.4 of the book: 1.5 % in lift, 0.08 degrees in the angle; in drag 1 % and 1.5 % from the instruments and the repeatability, and 3 % at Re 100 000 and 1.5 % from 200 000 on from differences along the span.

The models are the E387 (A), FX 63-137 (B) and SD7037 (B). Coordinates in `setup/`: the sections as designed, from the UIUC Airfoil Coordinates Database, <https://m-selig.ae.illinois.edu/ads/coord_database.html>. Our Reynolds numbers are those printed in the book; the revised ones are about 1 % lower. For the SD7037 at 102 000 the book's table has 102 200, our run 101 800.

The default equations and their sources: [the twelve sections](../../largest_lift_twelve_sections/reference/SOURCES.md).
