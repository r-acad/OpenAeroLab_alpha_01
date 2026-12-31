# one angle in a process of its own on the GPU, as the app ran it before the sweep process: does the last digit depend on the maths library's threads?
using TOML
cfg = TOML.parsefile(ARGS[1]); out = ARGS[2]; cfg["foil"] = replace(joinpath(dirname(ARGS[1]), "airfoil_cfd.dat"), '\\' => '/'); mkpath(out); cfg["outdir"] = replace(out, '\\' => '/')
open(io -> TOML.print(io, cfg), joinpath(out, "input.toml"), "w")
