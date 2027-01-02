# Sources

The reference is another program of this repository, the panel method `third_party/JXfoil`. Nothing here comes from a publication.

| File | From | How |
|---|---|---|
| `panel_method.csv` | `setup/run_polars.jl` with `setup/run.toml`, run on 1 January 2027, 160 panels | the program's output. `rfoil` are its default equations for the boundary layer, `xfoil` XFOIL's own |
| `../setup/naca0012_sharp.dat` | the form of NASA's turbulence site, <https://tmbwg.github.io/turbmodels/naca0012_val.html> | computed points |
