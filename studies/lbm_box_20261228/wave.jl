# wave.jl <kind> <steps> [slope off ...]: a uniform stream along a frictionless wall carries a weak wave that the flow equations keep exactly, but for viscosity; how much of it is left, row by row of cells from the wall, against the exact rate.
# kinds: streak  u'(y) along the stream, the same at every distance (a parallel flow); side  v'(s) sideways, a wave along the stream, carried with it; roll  a pair of rolls (sideways and wall-normal speeds of a stream function sin(k y) sin(pi d/2H)), along the stream the same
using KernelAbstractions, Printf
include("box.jl"); using .LBMBox; const B = LBMBox
const kind = ARGS[1]; const steps = parse(Int, ARGS[2]); const U = .08; const A = .004; const nu = parse(Float64, get(ENV, "NU", "2e-4")); const lam = parse(Float64, get(ENV, "LAM", "20"))
const cases = length(ARGS) > 2 ? [(parse(Float64, ARGS[i]), parse(Float64, ARGS[i+1])) for i in 3:2:length(ARGS)] : [(0., 0.), (.25, 0.), (.25, .125), (.5, 0.), (.5, .25), (1., 0.), (1., .5)]
function run(S, OF)
    T0 = time()
    c = 1/sqrt(1 + S^2); hh = 10.
    if S == 0; H = hh; nz = 2Int(H) + 2; nx = 40; sh = 0; sd = (x, y, z) -> min(z - 1, 2H + 1 - z); dir = (1., 0., 0.); nrm = (0., 0., 1.); s_ = (x, z) -> x; dd = (x, z) -> z - 1
    else; nz = round(Int, 2hh/c) + 4; H = (nz - 4)*c/2; nx = 4round(Int, 40c/4); sh = mod(round(Int, nx*S), nz); dd = (x, z) -> mod(z - S*x - 2 - OF, nz)*c; sd = (x, y, z) -> (d = dd(x, z); d <= 2H ? min(d, 2H - d) : -min(d - 2H, nz*c - d)); dir = (c, 0., c*S); nrm = (-c*S, 0., c); s_ = (x, z) -> x*c + (S*x + 2 + OF + dd(x, z)/c)*c*S; end
    L = S == 0 ? nx : nx/c; ny = Int(lam); ky = 2pi/ny; ks = 2pi*max(1, round(Int, L/lam))/L; kd = pi/2H
    pert = kind == "streak" ? ((s, y, d) -> (A*cos(ky*y), 0., 0.)) : kind == "side" ? ((s, y, d) -> (0., A*cos(ks*s), 0.)) : ((s, y, d) -> (0., A*sin(ky*y)*cos(kd*d)*kd/ky, -A*cos(ky*y)*sin(kd*d)))      # (along, sideways, off the wall)
    rate = nu*(kind == "streak" ? ky^2 : kind == "side" ? ks^2 : ky^2 + kd^2)
    u0(x, y, z) = (sd(x, y, z) <= 0 && return (0., 0., 0.); p = pert(s_(x, z), y, dd(x, z)); v = (U + p[1]) .* dir .+ p[3] .* nrm; (v[1], p[2], v[3]))
    s = B.setup(sd; nx, ny, nz, sh, nu, F=(0., 0., 0.), wall=Symbol(get(ENV, "WALL", "mirrorfree")), sample=3.5, sgs=:none, mix=0., u0, backend=CPU()); c != 1 && B.area!(s, 2.0nx*ny/c); S == 0 && B.area!(s, 2.0nx*ny)
    B.step!(s, steps); u = Float64.(B.velocity(s)); R = Dict{Float64,Vector{Float64}}()
    for k in 1:nz, j in 1:ny, i in 1:nx; x, y, z = i - .5, j - .5, k - .5; d = sd(x, y, z); d <= 0 && continue; ph = ks*(s_(x, z) - U*steps); q = get!(() -> zeros(5), R, round(d, digits=2)*(S != 0 && dd(x, z) > H ? -1 : 1)); ua = u[i, j, k, 1]*dir[1] + u[i, j, k, 3]*dir[3] - U; un = u[i, j, k, 1]*nrm[1] + u[i, j, k, 3]*nrm[3]
        if kind == "streak"; q[1] += ua*cos(ky*y); q[2] += cos(ky*y)^2; elseif kind == "side"; q[1] += u[i, j, k, 2]*cos(ph); q[2] += .5; q[3] += u[i, j, k, 2]*sin(ph); else; e = -cos(ky*y)*sin(kd*dd(x, z)); q[1] += un*e; q[2] += e^2; end; q[4] += un^2; q[5] += 1; end
    ds = sort(collect(keys(R))); amp(d) = sqrt(R[d][1]^2 + R[d][3]^2)/R[d][2]/A; ex = exp(-rate*steps)
    far = [d for d in ds if abs(d) > .6H]; for (nm, sg) in (S == 0 ? (("both", 1),) : (("climbed", 1), ("descended", -1))); pick = sort([d for d in ds if sg*d > 0 && abs(d) < 4], by=abs); @printf("slope %.2f off %.3f %-6s after %d steps, exact %.3f, mid-channel %.3f; left near the wall: %s %s\n", S, OF, kind, steps, ex, sum(amp.(far))/length(far), nm, join([@sprintf("%.2f:%.3f", abs(d), amp(d)) for d in pick], "  ")); end; fl = [d for d in ds]; ms = 0.; mn = 0; for k in 1:nz, j in 1:ny, i in 1:nx; sd(i - .5, j - .5, k - .5) > 0 || continue; ms += u[i, j, k, 1]*dir[1] + u[i, j, k, 3]*dir[3]; mn += 1; end; @printf("      mean speed %+.3f %% , %.1f s\n", 100*(ms/mn/U - 1), time() - T0); flush(stdout); end
for (S, OF) in cases; run(S, OF); end
