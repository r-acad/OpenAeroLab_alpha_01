# R4 on the small test case (tools/tests/pbcav_steady_march.jl): rules J1 to J4.
#   julia --startup-file=no --threads=6 --project=<copy>/src/pbcav small.jl <copy> [drop]
const SOLVER = ARGS[1]; const DROP = parse(Int, get(ARGS, 2, "1"))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); using .PBCav; const P = PBCav
include("residual.jl")
using Random
function case(; drop=1, alpha=4.0)
    k, src = P.read_knobs(Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_MARCH" => "steady", "PB_FOIL" => ENV["FOIL"],
        "PB_MESH" => "64,40,1e-3,1.30,40,16", "PB_MESH_TE_BASE" => "0", "PB_TURBULENCE" => "sst", "PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "10", "PB_DT" => "0.25", "PB_RE" => "6e6",
        "PB_ALPHA" => string(alpha), "PB_STEADY_TOL" => "1e-6", "PB_TURB_STEADY_TOL" => "1e-7", "PB_N_OUTER_MAX" => "40", "PB_VORTEX" => "point",
        "PB_CPL_AU" => "0.8", "PB_CPL_VISC_NONORTH" => "jacobian", "PB_TURB_OMEGA_BOUND" => "0.2", "PB_TURB_STEP_RELAX" => "0.5"))
    b = P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="test")); for _ in 1:drop; b = P.coarsen_blocks(b)[1]; end
    fs = P.FreeStream(; alpha); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); st = P.allocate_state(m)
    G, _, _ = P.kutta_circulation(m, bc, cfg, fs; work=w); P.vortex_projection_start!(st, m, bc, cfg, fs, G; work=w)
    (; fs, m, bc, cfg, w, st, pv=P.PointVortex(; relax=0.5, every=10, G))
end
c = case(; drop=DROP)
using Serialization; const SAVED = joinpath(SOLVER, "small_$DROP.jls")                       # the march's result, kept in the disposable copy
t = @elapsed if isfile(SAVED); x = deserialize(SAVED); for f in P.STATE_FIELDS; copyto!(getfield(c.st, f), x.st[f]); end; c.pv.G = x.G; P.set_farfield!(c.bc, c.m, c.fs, x.G)
else P.freeair_steady!(c.st, c.m, c.bc, c.cfg, c.fs; wall_cap=300.0, vortex=c.pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=c.w); serialize(SAVED, (st=Dict(f => getfield(c.st, f) for f in P.STATE_FIELDS), G=c.pv.G)); end
lw = P.LoadsWork(c.m); L0 = P.airfoil_loads!(lw, c.st, c.m, c.bc, c.w, c.cfg, c.fs)
@printf("march %.1f s, %d cells, C_L %.8f C_D %.8f G %.8f\n", t, c.m.nc, L0.CL, L0.CD, c.pv.G)
p = Prob(c.m, c.bc, c.cfg, c.fs, lw); a = c.fs.alpha
S = Store(Float64, p, c.st, c.w, lw); SD = Store(D12, p, c.st, c.w, lw); q = pack(p, c.st, c.pv.G); r = zeros(p.n)
_, cl, cd = residual!(r, S, p, q, a); @printf("balances: C_L %.8f C_D %.8f\n", cl, cd)
part(p, v) = [maximum(abs, view(v, i)) for i in (1:5:5p.nc, 2:5:5p.nc, 3:5:5p.nc, 4:5:5p.nc, 5:5:5p.nc, 5p.nc+1:5p.nc+p.nf, 5p.nc+p.nf+1:p.n-1, p.n:p.n)]
println("largest balance per block (x, y, mass, k, omega, flux, boundary flux, circulation): ", join([@sprintf("%.1e", x) for x in part(p, r)], " "))
tp = @elapsed pat = Pattern(p); @printf("colours %d, slots %d, %d directions, %.1f s\n", pat.ncol, pat.nslot, pat.ncol*pat.nslot, tp)
tj = @elapsed E = jacobian(SD, p, pat, q, a); @printf("Jacobian %d x %d, %d entries, %.1f s\n", p.n, p.n, nnz(E.A), tj)
# J1, J2 in a direction of the unknowns' own size
rng = MersenneTwister(1); x = randn(rng, p.n); for i in 1:p.nc, s in 4:5; x[cu(i, s)] *= q[cu(i, s)]; end
for f in 1:p.nf; x[fu(p, f)] *= hypot(c.m.Sx[f], c.m.Sy[f]); end; for b in 1:p.nb; x[bu(p, b)] *= P.is_wall_bc(c.bc.kind[b]) ? 0.0 : c.m.bSmag[b]; end        # a wall's flux is pinned at 0, a kink of the upwinding
Ax = E.A*x; dx = directional(SD, p, q, a, x); rel(u, v) = [m2 == 0 ? m1 : m1/m2 for (m1, m2) in zip(part(p, u .- v), part(p, v))]
println("J1 coloured against directional: ", join([@sprintf("%.1e", x) for x in rel(Ax, dx)], " "))
rp = similar(r); rm = similar(r)
if haskey(ENV, "R4_WHERE")                                                          # where J1 or J2 differ
    residual!(rp, S, p, q .+ 1e-6 .* x, a); residual!(rm, S, p, q .- 1e-6 .* x, a); fdx = (rp .- rm)./2e-6
    name(i) = i <= 5p.nc ? "cell $((i-1)÷5+1) eq $((i-1)%5+1)" : i <= 5p.nc + p.nf ? "face $(i-5p.nc) cells $(c.m.own[i-5p.nc]) $(c.m.nei[i-5p.nc])" : "bface $(i-5p.nc-p.nf)"
    for (lab, u, v) in (("matrix-directional", Ax, dx), ("matrix-differences", Ax, fdx), ("directional-differences", dx, fdx)), rng in (1:5:5p.nc, 5p.nc+1:5p.nc+p.nf)
        e = abs.(u[rng] .- v[rng]); k = sortperm(e; rev=true)[1:4]
        for i in k; j = rng[i]; ce = rowcell(p, j); @printf("%-24s %-28s diff %.2e of %.2e at x %.4f y %.4f\n", lab, name(j), e[i], abs(v[j]), c.m.xc[ce], c.m.yc[ce]); end
    end
    d1 = directional(SD, p, q, a, x); println("directional twice: ", join([@sprintf("%.1e", x) for x in rel(d1, dx)], " "))
    for s in 1:5; y = zeros(p.n); for i in 1:p.nc; y[cu(i, s)] = x[cu(i, s)]; end; println("slot $s alone: ", join([@sprintf("%.1e", x) for x in rel(E.A*y, directional(SD, p, q, a, y))], " ")); end
    y = zeros(p.n); y[5p.nc+1:5p.nc+p.nf] .= x[5p.nc+1:5p.nc+p.nf]; println("fluxes alone: ", join([@sprintf("%.1e", x) for x in rel(E.A*y, directional(SD, p, q, a, y))], " "))
    y = zeros(p.n); y[5p.nc+p.nf+1:end-1] .= x[5p.nc+p.nf+1:end-1]; println("boundary fluxes alone: ", join([@sprintf("%.1e", x) for x in rel(E.A*y, directional(SD, p, q, a, y))], " "))
    y = zeros(p.n); y[end] = x[end]; println("circulation alone: ", join([@sprintf("%.1e", x) for x in rel(E.A*y, directional(SD, p, q, a, y))], " ")); exit()
end
for h in (1e-5, 1e-6, 1e-7, 1e-8); residual!(rp, S, p, q .+ h.*x, a); residual!(rm, S, p, q .- h.*x, a); println("J2 step $h: ", join([@sprintf("%.1e", x) for x in rel(Ax, (rp .- rm)./2h)], " ")); end
# J3: Newton
function newton(q, a; steps=8, log=true)
    q = copy(q); local E, L
    for it in 1:steps
        E = jacobian(SD, p, pat, q, a); t = @elapsed L = solver(E.A, q, p); s = scaled(L, E.r)
        log && @printf("Newton %d: largest scaled balance %.2e, C_L %.10f C_D %.10f, LU %.1f s\n", it - 1, s, E.cl, E.cd, t)
        s < 1e-13 && break
        d = solve(L, -E.r); f = 1.0; for i in 1:p.nc, k in 4:5; j = cu(i, k); d[j] < 0 && (f = min(f, 0.9q[j]/(-d[j]))); end
        f < 1 && log && @printf("  step cut to %.3f\n", f); q .+= f .* d
    end
    q, E, L
end
q1, E1, L1 = newton(q, a)
# J4: the adjoint
dcl = E1.la - dot(tsolve(L1, E1.gl), E1.ra); dcd = E1.da - dot(tsolve(L1, E1.gd), E1.ra)
@printf("adjoint: dC_L/dalpha %.8f /deg  dC_D/dalpha %.8f /deg\n", deg2rad(dcl), deg2rad(dcd))
for h in (0.01, 0.001)
    _, Ep, _ = newton(q1, a + h; log=false); _, Em, _ = newton(q1, a - h; log=false)
    @printf("re-converged at +-%.3f deg: %.8f  %.8f  (ratio %.6f %.6f)\n", h, (Ep.cl - Em.cl)/2h, (Ep.cd - Em.cd)/2h, deg2rad(dcl)/((Ep.cl - Em.cl)/2h), deg2rad(dcd)/((Ep.cd - Em.cd)/2h))
end
