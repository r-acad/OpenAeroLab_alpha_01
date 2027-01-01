# ks_where.jl <repo> <campaign folder> <state.jls>: where the seconds of the transonic solver's exact matrix go
using Serialization, Printf, Profile
ENV["STAGE20_JAC"] = "dual"; include(joinpath(ARGS[1], "solvers", "transonic", "exact", "exact_lin.jl"))
st = deserialize(ARGS[3]); L = load_job(joinpath(ARGS[2], st.dir); level=st.level, vortex=isodd(length(st.x))); x = copy(st.x); setq!(L, x)
jacobian(L, x; verbose=false); s = @timed jacobian(L, x; verbose=false); @printf("matrix %.2f s, %.0f MB, garbage collection %.2f s\n", s.time, s.bytes/2^20, s.gctime)
tw = dual_twin(L); R = zeros(Dv, length(x)); residual_g!(R, tw); s = @timed (for _ in 1:10; residual_g!(R, tw); end); @printf("ten residuals %.2f s, %.0f MB, garbage collection %.2f s\n", s.time, s.bytes/2^20, s.gctime)
Profile.init(delay=0.002, n=10^8); Profile.clear(); @profile (for _ in 1:3; jacobian(L, x; verbose=false); end)
io = IOBuffer(); Profile.print(IOContext(io, :displaysize => (600, 220)); format=:flat, sortedby=:count, mincount=60, C=false); ls = split(String(take!(io)), "\n"); foreach(l -> occursin(r"@Base[/\\](boot|client|loading)|task\.jl|Threads", l) || println(l), ls[max(1, end-60):end])
