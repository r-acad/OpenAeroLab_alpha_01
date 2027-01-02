# Sources

**JXfoil**, the Julia panel program of this project (`third_party/JXfoil`), with the equations of Mark Drela's XFOIL. Run on 6 December 2026. Its own tests: [panel method](../../../panel_method).

| File | What |
|---|---|
| `jxfoil.csv` | lift, drag and transition against the angle, for N = 9 and N = 5; 159 points on the section |
| `points.csv`, `transition.csv` | the four cases that we computed, taken from the same table |
| `../setup/naca66mod312.dat` | the section: NACA 66(mod) thickness, 12 %, on the mean line a = 0.8 with 2 % camber |

Without laminar flow: XFOIL (Mark Drela, MIT), transition at 0.005 chord on both sides, 0 degrees: lift 0.1667, drag 0.00924 (7 December 2026).

On 28 December 2026 JXfoil's usual equations got [three published changes](../../../panel_method/largest_lift_twelve_sections/reference/SOURCES.md). The values here are older and use XFOIL's own.
