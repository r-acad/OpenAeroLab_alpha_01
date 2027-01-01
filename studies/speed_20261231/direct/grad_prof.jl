# grad_prof.jl <repo> <design.jl's arguments, iters=0>: the design tool under the profiler: which of its lines the time goes to
using Profile
const REPO_ = popfirst!(ARGS); Profile.init(delay=0.01, n=10^8); @profile include(joinpath(REPO_, "solvers", "hydrofoil", "design.jl"))
io = IOBuffer(); Profile.print(IOContext(io, :displaysize => (4000, 240)); format=:flat, sortedby=:count, mincount=40, C=false, threads=1:1); src = Dict(f => readlines(joinpath(REPO_, "solvers", "hydrofoil", f)) for f in ("design.jl", "cav_adjoint.jl", "cav_lin.jl"))
println("seconds on the main thread, by line")
for l in split(String(take!(io)), "\n"); m = match(r"^\s*(\d+)\s+(\d+)\s+(\S+)\s+(\d+)\s", l); m === nothing && continue; f = basename(replace(m[3], "\\" => "/")); haskey(src, f) || continue; ln = parse(Int, m[4]); @printf("%7.1f s  %s:%d  %s\n", parse(Int, m[1]) * 0.01, f, ln, first(strip(src[f][ln]), 130)); end
