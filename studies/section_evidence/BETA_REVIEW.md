# Independent review of the physical vapor observations

**Accepted** for registration and the six diagnostic CPU repeats. Source inspection only. No reviewer jobs or new measurements.

The original vapour field records the maximum of the stored reference composition, including the halo arrays. Keep that value and its original definition. The separate beta.jl driver reuses the frozen fixture and trial code, redirects the output prefix and observes only after each unchanged trial. It verifies both original manifests and the sampler's reference source. Each repeat must reproduce the accepted-step CSV byte for byte and the archived loads, composition, step count and retries exactly.

The physical observation uses the committed interior density, vapor species and cached pressure on both blocks. The full-field movie reader supplies a separate extraction of the same pressure inversion. The cross-check covers the peak, integrated represented volume and maximum phase closure error with the 64 eps(Float32) ceiling. This tests extraction and integration. Both readers share the thermodynamic formula.

Retain failures. Only compare complete, identity-checked runs with the quarter-step case of their own margin. Keep the distinction between effective refinement and an inactive time cap. Preserve the original records and seal the six observation files before reporting them. Startup evidence alone does not qualify operating loads or cavitation accuracy.
