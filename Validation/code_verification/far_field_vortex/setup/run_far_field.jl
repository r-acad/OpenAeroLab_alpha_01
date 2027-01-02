# run_far_field.jl <output folder> [exact | <width of the region>_none | <width>_vortex ...] : repeats this case with the repository's low-speed solver, on the processor
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/far_field_vortex/setup/run_far_field.jl my_results
# exact: three checks with an exact answer, in seconds. 10_none, 10_vortex, 20_..., 60_..., 120_...: laminar flow round NACA 0012, 8 degrees, Re 1000, in a region of that width and height in chords, without and with the vortex at the far boundary; 2 to 8 minutes each.
# Without a list: all nine. Adds to exact.csv, loads.csv and circulation.csv in the output folder.
using Printf
const SOLVER = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "solvers", "pbcav_s1030")); include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); const P = PBCav
const RE = 1000.0; const ALPHA = 8.0
add(file, head, line) = (isfile(file) || write(file, head*"\n"); open(f -> println(f, line), file, "a"); println(line); flush(stdout))
"The mesh: 18,432 cells, 192 round the section, first row 0.001 chords, growth 1.2; `H`: width and height of the region."
mesh(H) = P.freeair_mesh(P.freeair_call(; n_foil=192, n_wake=48, n_normal=64, dn1=1e-3, H, xmin=0.5 - H/2, xmax=0.5 + H/2))[3]
function exact(out)
    put(name, unit, got, want) = add(joinpath(out, "exact.csv"), "check,unit,computed,exact,difference", @sprintf("%s,%s,%.15g,%.15g,%.2e", name, unit, got, want, got - want))
    # the vortex's velocity against its complex potential, and its circulation on a circle
    worst = 0.0; for (x, y) in ((3.0, -2.0), (-20.0, 29.0), (30.5, 0.1), (0.25, 5.0)); u, v = P.point_vortex_velocity(x, y, 0.37, 0.25, 0.0); w = im*0.37/(2pi*complex(x - 0.25, y)); worst = max(worst, abs(u - real(w)), abs(v + imag(w))); end
    put("largest error of the vortex's velocity at four points", "stream", worst, 0.0)
    n = 4000; c = 0.0; for k in 0:n-1; t = 2pi*(k + 0.5)/n; x = 0.25 + 2.7cos(t); y = 2.7sin(t); u, v = P.point_vortex_velocity(x, y, 0.37, 0.25, 0.0); c += (u*sin(t) - v*cos(t))*2.7*2pi/n; end
    put("circulation of a vortex of 0.37 on a circle round it", "chord times stream", c, 0.37)
    # fluid at rest with the pressure 0.3 + 0.7 x - 1.1 y: the force on the section is its area times minus the slope
    m = mesh(60.0); fs = P.FreeStream(); bc = P.freeair_bcset(m, fs); cfg = P.PBConfig(; mu=1e-4, dt=0.05, nonorth=1.0); st = P.allocate_state(m); P.init_state!(st, m, (x, y) -> (0.0, 0.0, 0.3 + 0.7x - 1.1y))
    L = P.airfoil_loads!(P.LoadsWork(m), st, m, bc, P.pbwork(m, bc, cfg), cfg, fs); a = m.bna[m.foil]; b = m.bnb[m.foil]; A = abs(sum(m.xn[a] .* m.yn[b] .- m.xn[b] .* m.yn[a]))/2
    put("force along x of a pressure that grows by 0.7 a chord along x", "area and slope", L.Fx, -0.7A); put("force along y of a pressure that falls by 1.1 a chord along y", "area and slope", L.Fy, 1.1A)
    # a uniform stream at 5 degrees, the wall moving with it: five steps must leave it as it is
    U, V = P.uinf(P.FreeStream(; alpha=5.0)); kinds = Dict(t => (t == P.BT_OUTLET ? P.BC_PRESSURE_OUTLET : P.BC_FARFIELD) for t in unique(m.btag))
    bc = P.bcset(m; kinds, values=Dict{UInt8,Any}(P.BT_FAR => (U, V, 0.0), P.BT_FOIL => (U, V, 0.0), P.BT_OUTLET => (0.0, 0.0, 0.0))); st = P.allocate_state(m); P.init_state!(st, m, (x, y) -> (U, V, 0.0)); P.pbcav_march!(st, m, bc, cfg; max_steps=5)
    put("largest change of a uniform stream in five steps", "stream", max(maximum(abs, P.lev(st.ux, 2) .- U), maximum(abs, P.lev(st.uy, 2) .- V)), 0.0)
end
function run(out, H, vortex)
    m = mesh(Float64(H)); fs = P.FreeStream(; alpha=ALPHA); bc = P.freeair_bcset(m, fs); cfg = P.PBConfig(; mu=1/RE, dt=0.25, nonorth=1.0, n_outer_max=20); st = P.allocate_state(m); U, V = P.uinf(fs); P.init_state!(st, m, (x, y) -> (U, V, 0.0))
    w = P.pbwork(m, bc, cfg); P.project_start!(st, m, bc, cfg; work=w); pv = vortex ? P.PointVortex(; relax=0.5, every=10) : nothing; t0 = time()
    r = P.freeair_run!(st, m, bc, cfg, fs; wall_cap=7200.0, vortex=pv, max_steps=1500, steady_tol=1e-6, vortex_tol=1e-6, work=w); L = r.loads; kind = vortex ? "vortex" : "uniform stream"
    add(joinpath(out, "loads.csv"), "width,far_boundary,cl,cd,cd_pressure,cd_friction,cm_quarter,vortex,cells,steps,seconds,settled",
        @sprintf("%d,%s,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%d,%d,%.0f,%s", H, kind, L.CL, L.CD, L.CDp, L.CDf, L.CM, pv === nothing ? 0.0 : pv.G, m.nc, r.nstep, time() - t0, string(r.outcome) == "STEADY" ? "yes" : "no"))
    u = P.lev(st.ux, 1); v = P.lev(st.uy, 1)                                # the circulation on circles round the quarter chord, from the nearest cells, clockwise
    for R in (2.0, 3.0, 4.0); R < H/2 - 0.5 || continue; n = 1440; c = 0.0
        for k in 0:n-1; t = 2pi*(k + 0.5)/n; x = 0.25 + R*cos(t); y = R*sin(t); q = argmin((m.xc .- x).^2 .+ (m.yc .- y).^2); c += (u[q]*sin(t) - v[q]*cos(t))*R*2pi/n; end
        add(joinpath(out, "circulation.csv"), "width,far_boundary,radius,circulation,half_lift,ratio", @sprintf("%d,%s,%.0f,%.6f,%.6f,%.5f", H, kind, R, c, L.CL/2, 2c/L.CL)); end
end
isempty(ARGS) && (println("run_far_field.jl <output folder> [exact | <width>_none | <width>_vortex ...]"); exit(2))
const OUT = mkpath(abspath(ARGS[1])); const LIST = length(ARGS) > 1 ? ARGS[2:end] : ["exact"; [string(H, "_", k) for H in (10, 20, 60, 120) for k in ("none", "vortex")]]
for a in LIST; a == "exact" ? exact(OUT) : (q = match(r"^(\d+)_(none|vortex)$", a); q === nothing && error("unknown: ", a); run(OUT, parse(Int, q[1]), q[2] == "vortex")); end
