# totalp.jl <flow> <label> ... : total pressure outside the wall layers and the wake for flows with p stored (run_me.jl); 1 is exact there
using Serialization,Printf
for a in ARGS;f=deserialize(a);println(a," fields ",keys(f));end
