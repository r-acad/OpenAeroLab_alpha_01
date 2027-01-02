# Sources

**JXfoil**, the Julia panel program of this project (`third_party/JXfoil`), with the equations of Mark Drela's XFOIL. Run on 6 December 2026. Its own tests: [panel method](../../../panel_method).

| File | What |
|---|---|
| `jxfoil.csv` | lift, drag and transition at 0, 2 and 4 degrees; 801 points on the section |
| `transition.csv` | the six transition positions of the same runs, one in each row |
| `../setup/naca0012.dat` | NACA 0012 with a sharp trailing edge, as on NASA's Turbulence Modeling Resource |

On 28 December 2026 JXfoil's usual equations got [three published changes](../../../panel_method/largest_lift_twelve_sections/reference/SOURCES.md). The values here are older and use XFOIL's own.
