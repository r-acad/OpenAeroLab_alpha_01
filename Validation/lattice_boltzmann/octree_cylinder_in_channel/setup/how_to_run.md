# How to run it

From the repository's folder, on the processor with four threads:

```
julia --project=src/octree_q19 --threads=4 Validation/lattice_boltzmann/octree_cylinder_in_channel/setup/cylinder_in_channel.jl my_results name=re100_48 re=100 across=48 span=2 time=80
```

| Run | Settings |
|---|---|
| Reynolds number 20 | `re=20 across=16 span=2`, `re=20 across=32 span=2`, `re=20 across=48 span=2 time=30` |
| Reynolds number 100 | `re=100 across=16 span=2 time=80`, also with 32 and 48 |
| Variants at 20 on the coarsest mesh | `sigma=1` (no stabiliser), `sgs=wale`, `u=0.02`, `span=4` |
| The square channel with walls on all sides | `dim=3 re=20 across=16`, see [that case](../../octree_cylinder_in_square_channel/README.md) |

`across` is the number of coarse cells over the channel's height; the cylinder has 0.98 times as many fine cells in its diameter. Each run writes its forces in time and one line about itself. With `field=1` it also stores the flow for a picture.
