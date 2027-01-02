# The same answer on the processor and on the graphics card

**In one sentence:** a whole flow settles on the same lift and drag on both devices, to 4e-06 %, and single steps agree to the rounding of the numbers; but 17 of 302 results of single operations, and some terms of the Spalart-Allmaras model, missed the very tight limits written for them.

## What is tested
The low-speed solver runs on the processor or on an NVIDIA card with the same program. The two devices round numbers differently, and a fault in the card's part could hide there. So single operations, single steps, ten steps in a row and a whole flow were compared.

## The reference
The program itself on the other device. This says nothing about the flow model. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Whole flow | NACA 0012, Re 6 million, 14 degrees, turbulent, Airfoil Lab's Standard mesh of 73,728 cells; settled on both |
| Steps and operations | a made-up flow in a box (1,024 cells) and NACA 0012 at 10 degrees (59,200 cells), both devices from the same stored flow |
| Numbers | double precision on both |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift of a whole flow, processor against card | 1.43 | 1.43 | -1.40e-07 % | for information |  |
| Drag of a whole flow, processor against card | 0.0183 | 0.0183 | +3.88e-06 % | for information |  |
| Ten steps with fixed work, 1,024 cells: largest difference | 0 | 6.71e-14 | +6.71e-14 | 1.00e-10 | agrees |
| Ten steps with fixed work, 59,200 cells: largest difference | 0 | 5.06e-11 | +5.06e-11 | 1.00e-10 | agrees |
| Normal steps of the card that the processor would not accept, of 40 | 0 | 0 | 0 | 0 | agrees |
| Results of single operations outside their limit, of 302 | 0 | 17.0 | +17.0 | 0 | **does not agree** |
| Spalart-Allmaras: single terms, largest difference entry by entry | 0 | 2.03e-07 | +2.03e-07 | 1.00e-12 | **does not agree** |
| Spalart-Allmaras: the model's quantity after one solve | 0 | 2.38e-12 | +2.38e-12 | 1.00e-10 | agrees |
| Stall correction: largest relative difference of its terms | 0 | 2.58e-12 | +2.58e-12 | for information |  |
<!-- end of results -->

Limits: written before the runs of October and December. None was written for the whole flow and the stall correction, so these are for information.

![Lift and drag while the flow settles](results/way_to_the_answer.png)

## What to keep in mind
- **Why single operations missed.** The card multiplies and adds in one operation with one rounding, the processor in two. With that switched off on the card, all 169 results of the airfoil case were equal to the last bit. The limits for the residuals were also set below their own rounding error: the processor, adding in another order, misses them too. No fault of the card's program was found, and nothing was changed.
- **Spalart-Allmaras.** The model makes small differences in the distance to the wall larger (two parts in ten million in single entries near zero). After one solve the model's quantity agrees to 2 parts in a million million, inside its limit.
- The two whole flows were computed with versions of the solver nine days apart. They needed 165 steps on the card and 181 on the processor and took different ways, so this compares the answers, not the steps.
- One card, an RTX 3080. Other cards and other systems were not compared.
- The comparison of October was reviewed independently; the whole flow was not.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, traced a sample of our numbers to the raw files and read the set-up.

## Repeat it
From the repository's folder, once as it is (processor, about twenty minutes on four threads) and once with `lowspeed_gpu = true` in `setup/run.toml` (about a minute on the card):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl code_verification/processor_and_card my_results
```
