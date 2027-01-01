# ks_jac.jl <repo> <campaign folder> <state.jls>: the transonic solver's matrix at a stored flow by both of its ways: seconds, and where they go
include(joinpath(ARGS[1], "solvers", "transonic", "exact", "exact_lin.jl")); using Serialization, Profile
JAC_MODE == "dual" || include(joinpath(ARGS[1], "solvers", "transonic", "exact", "exact_lin_dual.jl"))
st = deserialize(ARGS[3]); L = load_job(joinpath(ARGS[2], st.dir); level=st.level, vortex=isodd(length(st.x))); x = copy(st.x); setq!(L, x)
println(st.dir, " level ", st.level, ": ", length(x), " unknowns, ", Threads.nthreads(), " threads, ", is_sa(L) ? "SA" : "SST"); Out = Dict{String,Any}()
for (name, f) in (("differences", () -> jacobian(L, x; verbose=false)), ("dual", () -> jacobian_dual(L, x; verbose=false)))
    f(); GC.gc(); s = @timed f(); Out[name] = s.value[1]; @printf("%-12s %.1f s, %.0f MB, garbage collection %.1f s\n", name, s.time, s.bytes/2^20, s.gctime); flush(stdout)
end
A, B = Out["differences"], Out["dual"]; r = 1 ./ max.(vec(maximum(abs, B; dims=2)), 1e-300); @printf("largest difference between the two, over the row's largest entry: %.1e\n", maximum(abs, nonzeros(Diagonal(r) * (A - B))))
tw = dual_twin(L); R = zeros(eltype(tw.s.rho), length(x)); t6 = minimum(@elapsed(residual_g!(R, tw)) for _ in 1:3); R0 = zeros(length(x)); t0 = minimum(@elapsed(residual!(R0, L)) for _ in 1:3); @printf("one residual %.3f s, with %d derivatives %.3f s, %d colours\n", t0, length(ForwardDiff.partials(R[1])), t6, colour_plan(L, 2).ncol)
Profile.init(delay=0.002, n=10^8); Profile.clear(); @profile (for _ in 1:8; residual_g!(R, tw); end); io = IOBuffer(); Profile.print(IOContext(io, :displaysize => (600, 200)); format=:flat, sortedby=:count, mincount=150, C=false); ls = split(String(take!(io)), "\n"); foreach(l -> occursin(r"@Base|Threads|task\.jl|client|KernelAbs", l) || println(l), ls[max(1, end-45):end])
