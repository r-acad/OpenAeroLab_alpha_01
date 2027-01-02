# Sources

The flow is the benchmark of Schaefer and Turek: a channel 0.41 m high and 2.2 m long, a cylinder of 0.1 m with its middle at (0.2, 0.2), a parabolic inflow at x = 0. Described in Turek and Schaefer, "Benchmark computations of laminar flow around cylinder", Notes on Numerical Fluid Mechanics 52, Vieweg 1996, pages 547-566 (citation as given on the pages below; we have not read the article).

**FeatFlow benchmark pages, TU Dortmund**, read on 1 January 2027:

| Reynolds number | Address | What was taken |
|---|---|---|
| 20 | <https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html> | drag 5.57953523384, lift 0.010618948146, pressure difference 0.11752016697 |
| 100 | <https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark2_re100.html> | the publishers' histories of drag and lift, archive `20141124_dfg_bench2_official.zip`, finest mesh (level 6) and time step (1/1600 s), from 9 to 10 s |

| File | How |
|---|---|
| `steady.csv` | copied; the pressure difference divided by the square of the mean speed (0.2 m/s) |
| `shedding.csv` | read by our program from the history: period from the upward crossings of the lift's middle value, mean drag over two whole periods, extremes of the lift |
| `period.csv` | one period of the same history, 60 points |
| `one.csv` | 1 by definition |

Uncertainty: the numbers at 20 are converged to more digits than shown here. At 100 the two finest meshes of the publishers differ by 0.02 % in the mean drag and 0.007 % in the period. The table on their page gives an older series with a mean drag 0.2 % lower (3.1884).
