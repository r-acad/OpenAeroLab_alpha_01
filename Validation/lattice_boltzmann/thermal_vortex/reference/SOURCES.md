# Sources

The reference is exact: a vortex in which pressure and centrifugal force balance and the entropy is the same everywhere is carried by the stream without any change.

Stream: density 1, pressure 1, speed (1, 1); ratio of the specific heats 1.4. With r the distance from the vortex's middle:

- speeds of the vortex: 5/(2 pi) exp((1 - r²)/2) times (-y, x)
- temperature: 1 - 0.4 x 25/(8 x 1.4 pi²) exp(1 - r²); density: temperature to the power 2.5; pressure: density times temperature

Box 10 by 10, repeated. At time 10 the vortex is back at its place. The same problem with the same numbers is used, for example, in: Liu, H., Jiao, X.: WLS-ENO: Weighted-Least-Squares Based Essentially Non-Oscillatory Schemes for Finite Volume Methods on Unstructured Meshes. 2016, <https://arxiv.org/abs/1602.02694>, section 5.2.3 (read by us; they stop at time 1).

`cut.csv` is this solution along the row of cells just below the middle, `exact.csv` the zero errors.
