# ks_fair.jl <repo> <campaign folder> <state.jls> <fd|dual>: seconds for the transonic solver's matrix, the better of two after one to compile
using Serialization, Printf; ENV["STAGE20_JAC"] = ARGS[4]; include(joinpath(ARGS[1], "solvers", "transonic", "exact", "exact_lin.jl"))
st = deserialize(ARGS[3]); L = load_job(joinpath(ARGS[2], st.dir); level=st.level, vortex=isodd(length(st.x))); x = copy(st.x); setq!(L, x)
a = @elapsed jacobian(L, x; verbose=false); t = minimum(@elapsed(jacobian(L, x; verbose=false)) for _ in 1:2); @printf("%-5s %d unknowns, %d threads: first %.1f s, then %.2f s\n", ARGS[4], length(x), Threads.nthreads(), a, t)
