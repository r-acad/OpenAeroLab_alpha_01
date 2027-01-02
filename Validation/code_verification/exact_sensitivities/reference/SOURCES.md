# Sources

There is no outside reference: the derivatives are compared with the solver's own flows, settled again at a slightly changed angle, transition point or shape.

| File | From |
|---|---|
| `settled_anew.csv`, rows 1 to 4 | runs of 30 December 2026: flows driven to the last digits by Newton's method at plus and minus 0.01 degree |
| `settled_anew.csv`, the other rows | the repository's test `tools/tests/pbcav_sensitivity.jl`, run on 1 January 2027; it settles a new flow for every small step |
