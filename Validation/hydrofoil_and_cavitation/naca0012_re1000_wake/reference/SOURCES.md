# Sources

| Short name | Citation |
|---|---|
| Di Ilio et al. 2018 | Di Ilio, Chiappini, Ubertini, Bella, Succi, *Fluid flow around NACA 0012 airfoil at low-Reynolds numbers with hybrid lattice Boltzmann method*, Computers and Fluids 166 (2018) 200-208, <https://doi.org/10.1016/j.compfluid.2018.02.014>; free copy <https://arxiv.org/abs/2006.10487> |
| Kurtulus 2015 | D. F. Kurtulus, *On the unsteady behavior of the flow around NACA 0012 airfoil with steady external conditions at Re=1000*, Int. J. Micro Air Vehicles 7 (2015) 301-326, <https://doi.org/10.1260/1756-8293.7.3.301> |
| Kurtulus 2016 | D. F. Kurtulus, *On the wake pattern of symmetric airfoils for different incidence angles at Re = 1000*, Int. J. Micro Air Vehicles 8 (2016) 109-139, <https://doi.org/10.1177/1756829316653700> |
| Mittal and Tezduyar 1994 | S. Mittal, T. E. Tezduyar, *Massively parallel finite element computation of incompressible flows involving fluid-body interactions*, Comput. Methods Appl. Mech. Engrg. 112 (1994) 253-282, <https://doi.org/10.1016/0045-7825(94)90029-9> |
| Cui et al. 2021 | X. Cui, Z. Wang, X. Yao, M. Liu, F. Yu, *A coupled two-relaxation-time lattice Boltzmann-volume penalization method for flows past obstacles*, <https://arxiv.org/abs/1901.08766> |

| File | From | How |
|---|---|---|
| `loads.csv`, lift and drag | Di Ilio et al., figures 10 and 11, which also show the values of Kurtulus and others | read from the axes, about 0.02 in lift and 0.01 in drag |
| `loads.csv`, frequency | 10 degrees: 0.8633 printed by Cui et al. (section 3.5); Mittal and Tezduyar print 0.862. 20 degrees: Kurtulus 2016, figure 15, +-0.02 | |
| `loads.csv`, swing | 10 degrees: Cui et al., figure 19. 20 degrees: Kurtulus 2015, figures 4 and 5 | read from the axes, +-0.005 and +-0.03 |
| `frequency.csv` | Kurtulus 2015: text, labels in figures 20 and 21; at 20 degrees figure 15 of Kurtulus 2016 | |
| `swing.csv` | Mittal and Tezduyar, figure 7; Cui et al., figure 19 | the level of the regular wake |

The frequency counts swings of the lift in the time the stream needs for one chord.
