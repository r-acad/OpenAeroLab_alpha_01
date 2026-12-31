# Stage 21 (development notes section 117, 1 Dec 2026): the JXfoil maximum lift of a stored design's outline with the optimiser's own estimator
# (jx_worker.jl's clmax_of and despike, read from that file), standalone, one process. Prints one line; with out=<file> also writes
# "clmax alpha status" there (the chains read the seed's value, the bound of every leg, from it).
#   julia --project=<repo>/third_party/JXfoil clmax_of_iter.jl <iter_NN.jls> [label=...] [a0=12] [a1=23] [da=1] [spike=0.05] [re=6e6]
#         [ncrit=9] [out=<file>]
using JXfoil, Printf, Serialization, SparseArrays, LinearAlgebra
include(joinpath(@__DIR__, "jx_equations.jl"))      # (30 Dec 2026) JX_MODEL: XFOIL's equations unless named otherwise
src = read(joinpath(@__DIR__, "jx_worker.jl"), String)
for name in ("function despike", "function clmax_of")
    i0 = findfirst(name, src).start; i1 = findnext("\nend\n", src, i0).stop; eval(Meta.parse(src[i0:i1]))
end
kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end]); num(k, d) = parse(Float64, get(kv, k, string(d)))
r = deserialize(ARGS[1]); f = tempname() * ".dat"
open(f, "w") do io; println(io, "OUTLINE"); for k in length(r.px):-1:1; @printf(io, "%.12f %.12f\n", r.px[k], r.py[k]); end; end
af = load_airfoil(f); t0 = time()
c = clmax_of(af; re=num("re", 6e6), ncrit=num("ncrit", 9.0), a0=num("a0", 12.0), a1=num("a1", 23.0), da=num("da", 1.0), spike=num("spike", 0.05))
@printf("%s: C_Lmax %.4f at %.2f deg (%s, %d points; %.0f s); thickness %.4f; points %s\n", get(kv, "label", ARGS[1]), c[1], c[2], c[4], c[3],
        time() - t0, r.thickness, join([@sprintf("%.0f:%.3f%s", p[1], p[2], p[3] ? "" : "u") for p in sort(c[5])], " "))
haskey(kv, "out") && open(kv["out"], "w") do io; @printf(io, "%.6f %.4f %s\n", c[1], c[2], c[4]); end
