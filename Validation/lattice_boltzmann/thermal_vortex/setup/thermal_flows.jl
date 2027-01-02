# thermal_flows.jl <output folder> [tubes] [moving] [standing] [vortex] : flows with an exact solution for the thermal finite volume (src/collision/pond), on the mesh the solver uses, equal cells and with a change of cell size.
#   from the repository's folder:  julia --project=src --threads=4 <this file> my_results
# All in double precision, no viscosity, gamma 1.4, MUSCL reconstruction (the solver's default), CFL number 0.3, two cells across in every direction that does not matter.
using Printf; const REPO = get(ENV, "LBM_REPOSITORY", normpath(joinpath(@__DIR__, "..", "..", "..", ".."))); const POND = joinpath(REPO, "src", "collision", "pond")
include(joinpath(POND, "pond_lbm_mesh.jl")); include(joinpath(POND, "pond_thermal_fv.jl")); using .PondLBMMesh, .PondThermalFV
const G = 1.4; const OUT = ARGS[1]; mkpath(OUT); wanted(s) = length(ARGS) == 1 || s in ARGS[2:end]; flow(q) = (q[1], q[2], 0., 0., q[3])
# ---- exact solutions, states (density, speed, pressure) ----
function star(l, r)      # pressure and speed between the two waves, by bisection
    f(p, q) = p > q[3] ? (p - q[3])*sqrt(2/((G + 1)*q[1])/(p + (G - 1)/(G + 1)*q[3])) : 2sqrt(G*q[3]/q[1])/(G - 1)*((p/q[3])^((G - 1)/2G) - 1)
    a = 0.; b = max(l[3], r[3]); while f(b, l) + f(b, r) + r[2] - l[2] < 0; b *= 2; end; for _ in 1:200; m = (a + b)/2; f(m, l) + f(m, r) + r[2] - l[2] > 0 ? (b = m) : (a = m); end; p = (a + b)/2; p, (l[2] + r[2] + f(p, r) - f(p, l))/2
end
function sample(s, l, r)      # state at x/t = s
    p, u = star(l, r); m = s <= u ? 1 : -1; q = m == 1 ? l : r; a = sqrt(G*q[3]/q[1]); v = m*q[2]; w = m*u; z = m*s      # mirrored for the right side
    if p > q[3]; c = v - a*sqrt((G + 1)/2G*p/q[3] + (G - 1)/2G); z <= c && return q; return (q[1]*(p/q[3] + (G - 1)/(G + 1))/((G - 1)/(G + 1)*p/q[3] + 1), u, p); end
    z <= v - a && return q; b = a*(p/q[3])^((G - 1)/2G); z >= w - b && return (q[1]*(p/q[3])^(1/G), u, p)
    c = 2/(G + 1)*(a + (G - 1)/2*(v - z)); (q[1]*(c/a)^(2/(G - 1)), m*2/(G + 1)*(a + (G - 1)/2*v + z), q[3]*(c/a)^(2G/(G - 1)))
end
"Normal shock: states before and behind for a gas that meets it at Mach number M, seen from the shock."
function shock(M); u = M*sqrt(G); d = (G + 1)*M^2/(2 + (G - 1)*M^2); (1., u, 1.), (d, u/d, 1 + 2G/(G + 1)*(M^2 - 1)); end
# ---- meshes: blocks of 2 x 2 x 2 cells ----
"Tube of n cells of size dx along x; cells half as large where `fine`(x of the block's middle)."
function tube(n, dx; fine=x -> false, codes=(1, 2, 1, 1, 1, 1))
    c = [(i, 1, 1) for i in 1:n÷2]; f = [(i, j, k) for m in 1:n÷2 if fine((2m - 1)*dx) for i in 2m-1:2m for j in 1:2 for k in 1:2]; lev(d, q) = (dx=d, active_block_coords=q, obstacle=falses(2, 2, 2, length(q)))
    build_pond_lbm_mesh(isempty(f) ? [lev(dx, c)] : [lev(dx, c), lev(dx/2, f)]; block_size=2, periodic=(false, true, true), boundary_codes=codes)
end
function run!(s, t); while s.time < t - 1e-12; advance!(s; dt_limit=t - s.time); end; s.rejected_steps == 0 || error("steps rejected"); primitives(s); end
"Means over the cells that share one x: x, size, density, speed, pressure."
function line(m, P); [(k = findall(==(x), m.x); (x, m.dx[k[1]], (sum(P[k, q])/length(k) for q in (1, 2, 5))...)) for x in sort(unique(m.x))]; end
place(R, q, v) = (for i in 2:length(R); a, b = R[i-1][q], R[i][q]; (a - v)*(b - v) <= 0 && a != b && return R[i-1][1] + (v - a)/(b - a)*(R[i][1] - R[i-1][1]); end; NaN)      # first x where quantity q passes v
# ---- shock tubes ----
if wanted("tubes")
    open(joinpath(OUT, "tubes.csv"), "w") do o; open(joinpath(OUT, "tube_errors.csv"), "w") do e
        println(o, "tube,mesh,cells,x,density,speed,pressure,density_exact,speed_exact,pressure_exact"); println(e, "tube,mesh,cells,steps,density_error,speed_error,pressure_error,density_percent,speed_percent,pressure_percent,shock_exact,shock")
        for (name, l, r, t) in (("Sod", (1., 0., 1.), (.125, 0., .1), .2), ("Lax", (.445, .698, 3.528), (.5, 0., .571), .13)), (mesh, N) in (("equal", (100, 200, 400)), ("fine part", (100, 200))), n in N
            m = tube(n, 1/n; fine=mesh == "equal" ? x -> false : x -> .6 < x < .8); s = ThermalFV(m; T=Float64, cfl=.3, freestream=flow(l), periodic=(false, true, true), initial=(i, x, y, z) -> flow(x < .5 ? l : r)); R = line(m, run!(s, t)); E = [sample((a[1] - .5)/t, l, r) for a in R]
            for (a, b) in zip(R, E); @printf(o, "%s,%s,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n", name, mesh, n, a[1], a[3:5]..., b...); end
            err = [sum(a[2]*abs(a[q+2] - b[q]) for (a, b) in zip(R, E)) for q in 1:3]; top = [maximum(abs(b[q]) for b in E) for q in 1:3]; p, u = star(l, r); xs = .5 + t*(r[2] + sqrt(G*r[3]/r[1])*sqrt((G + 1)/2G*p/r[3] + (G - 1)/2G)); back = [a for a in R if a[1] > .5 + t*u]
            @printf(e, "%s,%s,%d,%d,%.3e,%.3e,%.3e,%.4f,%.4f,%.4f,%.6f,%.6f\n", name, mesh, n, s.steps, err..., (100 .* err ./ top)..., xs, place(back, 5, (p + r[3])/2)); flush(e); println(name, " ", mesh, " ", n); flush(stdout); end; end; end
end
# ---- a shock that runs into gas at rest, over cells that become finer and coarser again ----
if wanted("moving")
    open(joinpath(OUT, "moving_shock.csv"), "w") do o; println(o, "mach,mesh,cells_per_length,place_exact,place,speed_percent,density_percent,pressure_percent,gas_speed_percent")
        for M in (1.2, 2., 3.), (mesh, dx) in (("equal", 1/32), ("equal", 1/64), ("fine part", 1/32)); a, b = shock(M); w = a[2]; l = (b[1], w - b[2], b[3]); r = (1., 0., 1.); T = 2/w
            m = tube(round(Int, 4/dx), dx; fine=mesh == "equal" ? x -> false : x -> 1.25 < x < 2.); s = ThermalFV(m; T=Float64, cfl=.3, freestream=flow(l), periodic=(false, true, true), initial=(i, x, y, z) -> flow(x < 1 ? l : r)); R = line(m, run!(s, T)); xs = place(R, 5, (l[3] + 1)/2); B = [q for q in R if 2. < q[1] < 2.8]; V = sum(q[2] for q in B); mid(k) = sum(q[2]*q[k] for q in B)/V
            @printf(o, "%g,%s,%g,%.4f,%.5f,%.4f,%.4f,%.4f,%.4f\n", M, mesh, 1/dx, 3., xs, 100((xs - 1)/2 - 1), 100(mid(3)/l[1] - 1), 100(mid(5)/l[3] - 1), 100(mid(4)/l[2] - 1)); flush(o); println("moving ", M, " ", mesh, " ", dx); flush(stdout); end; end
end
# ---- a standing shock kept for a long time ----
if wanted("standing")
    open(joinpath(OUT, "standing_shock.csv"), "w") do o; open(joinpath(OUT, "standing_profiles.csv"), "w") do e; println(o, "mach,mesh,cells_per_length,time,place_exact,place,density_percent,pressure_percent,speed_percent,width_cells"); println(e, "mach,mesh,x,density,pressure,density_exact,pressure_exact")
        for M in (1.2, 2., 3.), mesh in ("equal", "fine part"); a, b = shock(M); dx = 1/16; m = tube(192, dx; fine=mesh == "equal" ? x -> false : x -> x < 2, codes=(1, 1, 1, 1, 1, 1)); s = ThermalFV(m; T=Float64, cfl=.3, freestream=flow(a), periodic=(false, true, true), initial=(i, x, y, z) -> flow(x < 2 ? a : b))
            for t in (2., 6.); R = line(m, run!(s, t)); B = [q for q in R if 3. < q[1] < 4.]; mid(k) = sum(q[k] for q in B)/length(B); lo, hi = [place(R, 5, 1 + f*(b[3] - 1)) for f in (.1, .9)]
                @printf(o, "%g,%s,%g,%g,%.3f,%.5f,%.4f,%.4f,%.4f,%.2f\n", M, mesh, 1/dx, t, 2., place(R, 5, (1 + b[3])/2), 100(mid(3)/b[1] - 1), 100(mid(5)/b[3] - 1), 100(mid(4)/b[2] - 1), (hi - lo)/dx); flush(o)
                t == 6 && for q in R; 1 < q[1] < 4 && @printf(e, "%g,%s,%.5f,%.5f,%.5f,%.5f,%.5f\n", M, mesh, q[1], q[3], q[5], (q[1] < 2 ? a : b)[1], (q[1] < 2 ? a : b)[3]); end; end; println("standing ", M, " ", mesh); flush(stdout); end; end; end
end
# ---- a vortex carried once through a periodic box, diagonally ----
if wanted("vortex")
    be = 5.; W = 10.; wrap(d) = d - round(d/W)*W; ex(x, y, t) = (X = wrap(x - 5 - t); Y = wrap(y - 5 - t); q = X^2 + Y^2; g = be/2pi*exp((1 - q)/2); th = 1 - (G - 1)*be^2/(8G*pi^2)*exp(1 - q); d = th^(1/(G - 1)); (d, 1 - Y*g, 1 + X*g, 0., d*th))
    open(joinpath(OUT, "vortex.csv"), "w") do o; open(joinpath(OUT, "vortex_cut.csv"), "w") do e; println(o, "mesh,cells,steps,density_mean,density_mean_square,density_largest,speed_mean,pressure_mean,lowest_exact,lowest,mass_drift"); println(e, "mesh,cells,x,density,density_exact")
        for (mesh, n) in (("equal", 32), ("equal", 64), ("equal", 128), ("fine part", 32), ("fine part", 64)); dx = W/n; c = [(i, j, 1) for i in 1:n÷2 for j in 1:n÷2]; f = [(i, j, k) for (a, b, _) in c if mesh != "equal" && 2.5 < (2a - 1)*dx < 7.5 && 2.5 < (2b - 1)*dx < 7.5 for i in 2a-1:2a for j in 2b-1:2b for k in 1:2]; lev(d, q) = (dx=d, active_block_coords=q, obstacle=falses(2, 2, 2, length(q)))
            m = build_pond_lbm_mesh(isempty(f) ? [lev(dx, c)] : [lev(dx, c), lev(dx/2, f)]; block_size=2, periodic=(true, true, true))
            s = ThermalFV(m; T=Float64, cfl=.3, periodic=(true, true, true), initial=(i, x, y, z) -> ex(x, y, 0.)); M0 = conserved_totals(s); P = run!(s, W); V = sum(m.volume); E = [ex(m.x[i], m.y[i], W) for i in eachindex(m.x)]; d = [P[i, 1] - E[i][1] for i in eachindex(E)]; av(v) = sum(m.volume .* v)/V
            @printf(o, "%s,%d,%d,%.4e,%.4e,%.4e,%.4e,%.4e,%.5f,%.5f,%.1e\n", mesh, n, s.steps, av(abs.(d)), sqrt(av(d.^2)), maximum(abs, d), av([hypot(P[i, 2] - E[i][2], P[i, 3] - E[i][3]) for i in eachindex(E)]), av([abs(P[i, 5] - E[i][5]) for i in eachindex(E)]), minimum(q[1] for q in E), minimum(P[:, 1]), conserved_totals(s)[1]/M0[1] - 1); flush(o)
            for x in sort(unique(m.x)); k = [i for i in eachindex(m.x) if m.x[i] == x && 0 <= 5 - m.y[i] < m.dx[i]]; isempty(k) && continue; @printf(e, "%s,%d,%.5f,%.6f,%.6f\n", mesh, n, x, sum(P[k, 1])/length(k), sum(E[i][1] for i in k)/length(k)); end; println("vortex ", mesh, " ", n); flush(stdout); end; end; end
end
println("done")
