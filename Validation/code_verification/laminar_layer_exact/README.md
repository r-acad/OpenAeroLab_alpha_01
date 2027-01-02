# The laminar layer behind the prediction of transition

**In one sentence:** the program finds the place where a laminar layer separates within 4 % of the exact one; on a flat plate it puts transition a third too far back, because the relations it uses, those of XFOIL, give the layer there a slightly wrong shape.

## What is tested
To predict transition, the solver marches a laminar layer along the wall, driven by the pressure of its own flow, and adds up how much small waves in it grow. Two events end the march: the layer separates, or the waves have grown by a chosen factor, *e* to the power 9 for instance. This case feeds the march with flows whose answer is known.

## The reference
The boundary-layer equations themselves, solved by [this case's script](setup/run_laminar_layer.jl) on a fine grid across the layer, for four flows: a speed that falls in a straight line, the speed sin *s* round a round body, speeds *s*^*m*, and a flat plate. Begun at a sharp edge, our solution of the first flow meets the published place of separation (last row of the table). For transition the program's law of growth is put along the exact layer, so the law itself is not tested here. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | the laminar march of the low-speed solver (`transition.jl`), called alone with a given speed along the wall; no flow is computed |
| Program's layer | two equations for the thickness and the shape of the layer, closed by XFOIL's relations for friction and dissipation |
| Exact layer | 101, 201 and 401 points across it; separation moves by 0.03 % and less between the last two |
| Stations | 42 to 4,000 along the wall, 60 to 3,000 on the plate; the results move by 0.1 % at most |
| Run | 1 January 2027 on the processor, under two minutes |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Speed falling in a line, 4,000 stations: separation, share of the distance to rest | 0.121 | 0.125 | +0.00404 | 0.00600 | agrees |
| The same, 42 stations near the separation 0.012 apart, 61 positions: first place | 0.121 | 0.125 | +0.00404 | 0.00600 | agrees |
| The same: last place | 0.121 | 0.125 | +0.00404 | 0.00600 | agrees |
| Speed sin s, 4,000 stations: separation | 1.82 | 1.84 | +0.671 % | 5.00 % | agrees |
| Speed sin s, 100 stations: separation | 1.82 | 1.84 | +0.675 % | 5.00 % | agrees |
| Speed s^m: steepest m that the layer bears | -0.0904 | -0.0938 | -0.00338 | 0.0300 | agrees |
| Flat plate, waves grown by e^9, against the exact layer: Re of the distance, millions | 3.05 | 4.02 | +31.6 % | 3.00 % | **does not agree** |
| Flat plate, e^5, against the exact layer | 1.35 | 1.82 | +34.9 % | 3.00 % | **does not agree** |
| Flat plate, e^9, against the layer of the program's own relations | 4.02 | 4.02 | -0.0884 % | 3.00 % | agrees |
| Flat plate, e^5, against the layer of the program's own relations | 1.82 | 1.82 | -0.0106 % | 3.00 % | agrees |
| Flat plate: shape factor of the layer | 2.59 | 2.57 | -0.893 % | for information |  |
| Flat plate: momentum thickness times the root of Re, over s | 0.664 | 0.666 | +0.286 % | for information |  |
| Relation for the friction, all layers that keep their shape | see figure | see figure | 0.00797 (mean of 29 points) | for information |  |
| Relation for the dissipation, the same layers | see figure | see figure | 0.133 % (mean of 29 points) | for information |  |
| The reference itself: our solution of the equations against the published place of separation | 0.120 | 0.120 | -0.147 % | for information |  |
<!-- end of results -->

Limits, written before the run: those of the program's automatic test. There the 3 % for the plate are meant for the layer of the program's own relations; here they are also put to the exact layer, the harder question.

![Growth of the waves along a flat plate; the line of the program's relations lies under the program's own](results/plate.png)

![Friction and dissipation of layers that keep their shape](results/relations.png)

## What to keep in mind
- **On a flat plate transition comes a third too late.** The exact layer has the shape factor 2.591, the program's 2.568. The difference is under 1 %, but the law of growth is very sensitive to the shape: the waves start later and grow more slowly. Exponent 9 in the program is 10.7 on the exact layer, and 5 is 6.3. The march itself does what its relations say (the two rows after that).
- **The relations are XFOIL's** (Drela and Giles, 1987), one set for all kinds of layers. Our panel method uses the same relations for laminar layers and the same law of growth, so it should show the same shift. An exponent that was fitted to a wind tunnel with such a program contains the shift; one worked out from the turbulence of the stream does not.
- How large the shift is on a section was not computed: there the speed first rises and then falls, and the relations have other errors. The comparisons with measured transition are the test for that: [NLF(1)-0416](../../low_speed/nlf0416_re1m_transition/README.md), [NACA 0012](../../low_speed/naca0012_free_transition_ladson/README.md).
- Separation comes late too, by 3.3 % where the speed falls in a line and by 0.7 % on the round body.
- The limit for the speed *s*^*m*, 0.03, is wide: a third of the value itself. The difference found is 0.0034, or 4 %.
- All flows but one begin at a stagnation point with a short rise of the speed, as on a section. This is why the exact separation of the falling speed is 0.1213 here and 0.1199 in books, where the layer begins at a sharp edge.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, read the set-up and repeated the calculation with the same result.

## Repeat it
From the repository's folder, on the processor, in under two minutes:

```
julia --startup-file=no --threads=2 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/laminar_layer_exact/setup/run_laminar_layer.jl my_results
```
