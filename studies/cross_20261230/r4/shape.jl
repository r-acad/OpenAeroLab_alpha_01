# R4, J5: gradients by shape on the small case.   julia ... shape.jl <copy> [drop]     (bash run_small.sh does the environment: SCRIPT=shape.jl)
const SOLVER = ARGS[1]; const DROP = parse(Int, get(ARGS, 2, "1"))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); using .PBCav; const P = PBCav
include("residual.jl"); include("newton.jl"); using Serialization
rows = [split(replace(l, "," => " ")) for l in readlines(ENV["FOIL"])]; pts = [parse.(Float64, r) for r in rows if length(r) == 2 && tryparse(Float64, r[1]) !== nothing]
const X0 = first.(pts); const Y0 = last.(pts); const LE = argmin(X0); side(i) = Y0[i] >= 0 ? 1.0 : -1.0
modes = ("thickness" => (x, s) -> s*sqrt(max(x, 0.0))*(1 - x), "camber" => (x, s) -> 4x*(1 - x), "nose" => (x, s) -> s*x*(1 - x)*exp(-(x/0.1)^2))
function foil(mode, h)
    f = joinpath(dirname(SOLVER), "shape_$(getpid()).dat")
    open(io -> (println(io, "shape"); for i in eachindex(X0); println(io, X0[i], " ", Y0[i] + (h == 0 ? 0.0 : h*mode(X0[i], side(i)))); end), f, "w"); f
end
function case(path; alpha=4.0)
    k, src = P.read_knobs(Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_MARCH" => "steady", "PB_FOIL" => path,
        "PB_MESH" => "64,40,1e-3,1.30,40,16", "PB_MESH_TE_BASE" => "0", "PB_TURBULENCE" => "sst", "PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "10", "PB_DT" => "0.25", "PB_RE" => "6e6",
        "PB_ALPHA" => string(alpha), "PB_STEADY_TOL" => "1e-6", "PB_TURB_STEADY_TOL" => "1e-7", "PB_N_OUTER_MAX" => "40", "PB_VORTEX" => "point",
        "PB_CPL_AU" => "0.8", "PB_CPL_VISC_NONORTH" => "jacobian", "PB_TURB_OMEGA_BOUND" => "0.2", "PB_TURB_STEP_RELAX" => "0.5"))
    b = P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="test")); for _ in 1:DROP; b = P.coarsen_blocks(b)[1]; end
    fs = P.FreeStream(; alpha); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); st = P.allocate_state(m); P.init_state!(st, m, (x, y) -> (1.0, 0.0, 0.0)); P.init_turbulence!(st, m, bc, cfg; work=w)
    (; fs, m, bc, cfg, w, st, lw=P.LoadsWork(m))
end
stores(c) = (p = Prob(c.m, c.bc, c.cfg, c.fs, c.lw); (p, Store(Float64, p, c.st, c.w, c.lw), Store(D12, p, c.st, c.w, c.lw)))
c = case(foil(modes[1][2], 0.0)); x = deserialize(joinpath(SOLVER, "small_$DROP.jls")); for f in P.STATE_FIELDS; copyto!(getfield(c.st, f), x.st[f]); end
p, S, SD = stores(c); a = c.fs.alpha; pat = Pattern(p); q, E, L = newton(SD, p, pat, pack(p, c.st, x.G), a)
yl = tsolve(L, E.gl); yd = tsolve(L, E.gd); println(@sprintf("C_L %.9f C_D %.9f", E.cl, E.cd))
for (name, mode) in modes, h in (1e-4, 1e-5)
    at = map((h, -h)) do d; e = case(foil(mode, d)); pe, Se, SDe = stores(e); r = zeros(pe.n); _, cl, cd = residual!(r, Se, pe, q, a); (; pe, SDe, r, cl, cd, dx=maximum(abs, Array(e.m.xn) .- Array(c.m.xn))/h); end
    dr = (at[1].r .- at[2].r)./2h; gl = (at[1].cl - at[2].cl)/2h - dot(yl, dr); gd = (at[1].cd - at[2].cd)/2h - dot(yd, dr)
    N = map(z -> newton(z.SDe, z.pe, Pattern(z.pe), q, a; log=false)[2], at); dl = (N[1].cl - N[2].cl)/2h; dd = (N[1].cd - N[2].cd)/2h
    @printf("J5 %-10s step %.0e: adjoint %.7f %.7f   re-converged %.7f %.7f   ratio %.5f %.5f   (nodes move %.1f times the step at most)\n", name, h, gl, gd, dl, dd, gl/dl, gd/dd, at[1].dx); flush(stdout)
end
