# dump.jl <solver folder> <run folder> <flows .jls> <out .jls>: the exact matrix of a settled low-speed flow, scaled as `Factors` in sensitivity.jl does, for the race of the direct solvers
const SOLVER, CASE, IN, OUT = ARGS[1:4]
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); include(joinpath(SOLVER, "src", "pbcav", "sensitivity.jl")); using .PBCav, .PBCavSensitivity, Serialization, Printf, LinearAlgebra, SparseArrays
const P = PBCav; const S = PBCavSensitivity
line(re) = (l = filter(contains(re), readlines(joinpath(CASE, "solver.log"))); isempty(l) ? "" : last(l)); env = Dict{String,String}()
let t = split(line(r"^PB KNOBS:"))[3:end]; for (i, x) in enumerate(t); (endswith(x, "(default)") || get(t, i + 1, "") == "(default)") && continue; k, v = split(x, "="; limit=2); env[k] = v; end; end
for k in ("PB_BACKEND", "PB_SPEED", "PB_SPEED_DEV", "PB_OUT_DIR", "PB_RESTART", "PB_CPL_GS", "PB_DOT", "PB_GRAPHS", "PB_SYNC"); delete!(env, k); end; env["PB_FOIL"] = joinpath(CASE, basename(env["PB_FOIL"]))
k, src = P.read_knobs(env); call = P.mesh_call(k, src); b0 = P.cblocks(P.generate_v1(call); label="pbcav"); rm_ = P.remap_spec(k); rm_ === nothing || (b0 = P.remap_columns(b0, rm_).blocks); b = P.freeair_blocks(P.refine_blocks(b0, k, call))
const m = P.build_faces(b)
function case(a); fs = P.FreeStream(; alpha=a); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); P.set_laminar!(w.turb, m, P.CPU()); SteadyCase(m, bc, cfg, fs, w; vortex=k["PB_VORTEX"] == :point); end
F = deserialize(IN); r = F isa AbstractVector ? F[end] : F; C = case(r.alpha); C.n == length(r.q) || error("not the same mesh")
t = @elapsed pat = S.Pattern(C); tj = @elapsed E = S.linearise(C, S.Store(S.Dual, C), pat, r.q, r.alpha); tj2 = @elapsed E = S.linearise(C, S.Store(S.Dual, C), pat, r.q, r.alpha)
c = S.sizes(C, r.q); T = S.mass_rows(C); B = T*E.A*Diagonal(c); d = 1 ./ S.rowmax(B); B = Diagonal(d)*B; n = C.n; h = d .* (T*(-E.r))
serialize(OUT, (; B=B[1:n-1, 1:n-1], rhs=h[1:n-1], g=Vector(B[n, 1:n-1]), cells=C.nc, alpha=r.alpha))
@printf("%d cells, %d unknowns, %d entries; pattern %.1f s, exact matrix %.1f s (first %.1f with compilation), %d threads\n", C.nc, n, nnz(B), t, tj2, tj, Threads.nthreads())
