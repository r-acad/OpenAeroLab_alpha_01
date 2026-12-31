# r2_field.jl : pressure field and wall pressure of stored flows of the hydrofoil solver, for picture_room.jl.   julia --startup-file=no --project=<public repository>/src r2_field.jl <out.jls> <tag> ...
using Printf
include(joinpath(@__DIR__, "..", "cav_newton_20261122", "cav_adjoint.jl"))
out = Dict{String,Any}()
for tag in ARGS[2:end]
    S = deserialize(joinpath(@__DIR__, "..", "cav_newton_20261122", "results", tag, "state.jls")); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P)
    apply_options!(saved_options(S)); F = functionals(C, S.q); cp, _ = wall_cp(C, S.q); r = G.NIW+1:G.NIW+G.NIF
    x = [(G.X[k, 1] + G.X[k+1, 1])/2 for k in r]; y = [(G.Y[k, 1] + G.Y[k+1, 1])/2 for k in r]
    f = [(eos(P, S.q[1, i, j], S.q[4, i, j])[1] - P.pref)/P.qinf for i in axes(S.q, 2), j in axes(S.q, 3)]
    @printf("%s angle %.4f CL %.5f CD %.6f wall Cp %.4f to %.4f; field %s %.4f to %.4f; nodes %s\n", tag, P.alpha_deg, F.cl, F.cd, extrema(cp)..., string(size(f)), extrema(f)..., string(size(G.X)))
    out[tag] = (; X=Matrix(G.X), Y=Matrix(G.Y), cp=f, x, y, wall=collect(cp), alpha=P.alpha_deg, cl=F.cl, cd=F.cd)
end
serialize(ARGS[1], out)
