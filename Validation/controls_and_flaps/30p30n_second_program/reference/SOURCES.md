# Sources

**Zhang, S., Li, H. and Zhang, Y.: Aerodynamic Prediction of a CRM High-lift Configuration using a modified three equation turbulence model. arXiv 2402.17332, 2024**, <https://arxiv.org/abs/2402.17332>.

| File | From | How |
|---|---|---|
| `lift.csv` | figure 9(a), the curve of the SST model | read by eye from the page image on 29 December 2026; reading error 0.03 in lift |
| `flap_lift.csv` | figure 9(c) (page 13), the curve of the SST model and the measured circles | read by eye from the enlarged page image on 1 January 2027; reading error 0.005 |
| `largest.csv` | the highest point of `lift.csv` | no curve was drawn through the points |

CFL3D is NASA's program (version 6.7 here); the source cites Menter, AIAA Journal 32 (1994), for the turbulence model and does not say which form of SST was run. The calculation was made by the authors of the paper, not by NASA. The paper is not in the public folder; get it at the address above.
