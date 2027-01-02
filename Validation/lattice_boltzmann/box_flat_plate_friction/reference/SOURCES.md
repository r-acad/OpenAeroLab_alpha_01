# Sources

**Nagib, H. M.; Chauhan, K. A.; Monkewitz, P. A.: Approach to an asymptotic state for zero pressure gradient turbulent boundary layers. Philosophical Transactions of the Royal Society A 365 (2007), pages 755-770.** <https://doi.org/10.1098/rsta.2006.1948>. The relation called "Coles-Fernholz 2" there:

Cf = 2 [ln(Re_theta)/0.384 + 4.127]^-2

It is a fit to friction measured with oil films on flat plates. **We did not read the paper itself.** The formula and its two constants were read in a later paper, of which one author is the same, that reproduces the table of the first: <https://arxiv.org/abs/2312.01184>, figure 2.

| File | From | How |
|---|---|---|
| `law.csv` | the formula above | computed |
| `plate.csv`, `ratio` | | 1 by definition: our friction is divided by the law at the layer's own momentum thickness |
| `plate.csv`, `shear_middle` | our limit | the middle of the band 0.80 to 1.20 that was set before the runs |
| `plate.csv`, `shear_layer`; `shear.csv` | our own calculation | the balance of momentum of a layer with the speed profile given at the inflow, growing as its friction asks: at 0.3 of the thickness where the speed reaches 99 % it carries 0.846 of the friction (0.823 at 0.3 of the thickness it is built with, which is 1.1 times larger) |

Reading error: none for the formula. The later paper gives the accuracy of friction measured with oil films as about 1.5 %; we take that as the uncertainty of the law.
