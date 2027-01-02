# Sources

There is no outside source. The flows are made up of a constant, straight slopes and sine waves in x and y; their numbers stand in the program [`setup/made_up_flow.jl`](../setup/made_up_flow.jl). The source that each flow needs to satisfy the equations exactly is worked out with exact derivatives in the same program and averaged over every cell.

| File | What |
|---|---|
| `designed_order.csv` | 2 for every part: the scheme is designed so that halving the cells divides the error by four |
| `slope.csv` | lines of that slope for the figure |

The method is known as the method of manufactured solutions.
