# Independent pre-data review of Case 6 turbulence sensitivity

**Accepted** for one additional Case 6 run and a separate comparison against the archived half-range SST control. Inspected SA.md, sa.jl, sa_read.jl, gas.sh, the original study reader, KS driver and solver options. No reviewer jobs or new measurements.

The new arm preserves the driver preset, flux, cold-start sequence, three grids, 3% prescribed production ramp on each side, viscosity, thread gate, iterations and load tolerances. The solver uses the trip field in the SA production term. The driver receives ratio 3, cb2 as a source and an explicit zero compressibility correction. Report that choice because the driver's automatic SA correction would be active at this Mach number. Turbulence initialization is inherently model specific.

Register before launch. The fresh arm directory, wall export and node receipts follow the original driver. Freeze the completed raw record before scoring. The reader verifies both source and output groups and the saved SA settings. Its substitutions select the SA arm beside the original SST arm in the registered comparison. The pressure sign, supported taps, nominal shock search, mesh identity, load, residual and mass checks and preference rules remain the same. Preserve failed or incomplete runs as such if scoring cannot proceed.

This follow-up was prompted by earlier measured discrepancies. Report it as a local sensitivity, separately from the half-range versus shear result. Keep mesh and absolute error warnings visible regardless of relative preference. There is no basis here for adopting a new production default or extending an operating range.
