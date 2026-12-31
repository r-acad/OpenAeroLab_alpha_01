using Printf, KernelAbstractions
const ROOT = raw"<workspace>\02_PRIVATE_PROJECT_DEVELOPMENT\TEMP_DELETEABLE\ui1b"
include(joinpath(ROOT, "apps", "airfoil_web", "src", "backends", "cfd_backend.jl")); const B = CFDBackend
include(joinpath(ROOT, "solvers", "pbcav_s1030", "src", "pbcav", "PBCav.jl"))
include(joinpath(ROOT, "src", "cmesh", "cmesh_quality_metrics.jl")); const Q = CMeshQualityMetrics
const OUTD = joinpath(@__DIR__, "..", "review_mesh")
"write a Selig file (x, y from the upper trailing edge around the nose to the lower one), normalised as import_dat does"
function selig(name, x, y; fmt=17, normal=true)
    if normal
        xmin, xmax = extrema(x); c = xmax - xmin; yl = y[argmin(x)]; x = (x .- xmin)./c; y = (y .- yl)./c
    end
    p = joinpath(mkpath(joinpath(OUTD, "foils")), name * ".dat")
    open(p, "w") do io
        println(io, name)
        for k in eachindex(x); fmt == 17 ? @printf(io, "%.17g %.17g\n", x[k], y[k]) : println(io, round(x[k]; digits=fmt), " ", round(y[k]; digits=fmt)); end
    end
    p
end
function naca4(m, p, t, x; te=0.0)
    yt = 5t*(0.2969sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1015x^4) + te*x/2
    yc, dy = x < p ? (m/p^2*(2p*x - x^2), 2m/p^2*(p - x)) : (m/(1-p)^2*((1-2p) + 2p*x - x^2), 2m/(1-p)^2*(p - x))
    m == 0 && (yc = dy = 0.0)
    th = atan(dy); (x - yt*sin(th), yc + yt*cos(th)), (x + yt*sin(th), yc - yt*cos(th))
end
"NACA four-digit with own stations on each side"
function naca_xy(m, p, t, xu, xl; te=0.0)
    U = [naca4(m, p, t, x; te)[1] for x in sort(xu; rev=true)]; L = [naca4(m, p, t, x; te)[2] for x in sort(xl)][2:end]
    vcat(first.(U), first.(L)), vcat(last.(U), last.(L))
end
cosx(n) = [(1 - cos(pi*k/n))/2 for k in 0:n]
halfcos(n) = [1 - cos(pi/2*k/n) for k in 0:n]
"the app's case for a file: the knobs, the unrefined blocks; old=true: HEAD's knobs"
function case(path; resolution="standard", flap=0.0, side="lower", refine="off", old=false, extra=Dict())
    dir = mktempdir()
    flow = Dict{String,Any}("reynolds"=>3e6, "alpha_deg"=>2.0, "lowspeed_topology"=>"ch_native", "lowspeed_resolution"=>resolution)
    flap > 0 && merge!(flow, Dict("gurney_height"=>flap, "gurney_mode"=>side, "gurney_refine"=>refine))
    naca = occursin(r"^\d{4}$", path)
    source = naca ? Dict{String,Any}("kind"=>"naca4", "id"=>path) : Dict{String,Any}("kind"=>"dat", "id"=>basename(path))
    ls = B.lowspeed_ch_configuration(flow)
    foil, _, gap = B._lowspeed_ch_geometry(Dict("airfoil"=>source, "flow"=>flow), naca ? "" : path, dir, flow)
    kn = B._lowspeed_ch_knobs(ls, gap)
    old && (kn["PB_MESH_LE_DS"] = "0"; delete!(kn, "PB_MESH_REFINE")); merge!(kn, extra)
    k, src = PBCav.read_knobs(merge(kn, Dict("PB_DOMAIN"=>"freeair", "PB_FOIL"=>foil, "PB_ALPHA"=>"2", "PB_RE"=>"3e6")))
    call = PBCav.mesh_call(k, src)
    (; kn, k, call, foil, gap)
end
gen(c) = PBCav.remap_columns(PBCav.cblocks(PBCav.generate_v1(c.call); label="t"), PBCav.remap_spec(c.k)).blocks
function checks(b, k)
    b, plan = PBCav.apply_baffle(PBCav.freeair_blocks(b), k)
    m = plan === nothing ? PBCav.build_faces(b; backend=CPU()) : PBCav.build_faces(b; backend=CPU(), baffle=plan)
    s = Q.quality_summary(b.X, b.Y, b.NIW, b.NIF; strip=(X=b.Xs, Y=b.Ys)); a = PBCav.mesh_audit(m)
    f = vcat([@sprintf("%s %.4g > %.4g", n, v, l) for (n, v, l, ok) in PBCav.mesh_audit_gates(a) if !ok], Q.gate_failures(Q.quality_gates(s; cavitating=false, strip_grade=true)))
    (; f, a, s, plan, b, m)
end
short(e) = first(replace(sprint(showerror, e), '\n'=>' '), 230)
"one line: the stage reached and what failed"
function try_case(path; kw...)
    c = try case(path; kw...) catch e; return "KNOBS: " * short(e) end
    ds = @sprintf("%.2e", c.call.le_ds)
    b0 = try gen(c) catch e; return "ds $ds GENERATE: " * short(e) end
    io = IOBuffer()
    b = try redirect_stdout(devnull) do; PBCav.refine_blocks(b0, c.k, c.call); end catch e; return "ds $ds REFINE: " * short(e) end
    r = try checks(b, c.k) catch e; return "ds $ds FACES: " * short(e) end
    @sprintf("ds %s turn %.2f theta %.1f minang %.1f rt_foil %.3f gap %.2e %s", ds, PBCav.wall_turn(b), r.a.theta_max, r.a.angle_min, r.a.rt_foil_max, c.gap, isempty(r.f) ? "PASS" : "FAIL " * join(r.f, "; "))
end
function compare(name, path; kw...)
    @printf("%-34s NEW %s\n%-34s OLD %s\n", name, try_case(path; kw...), "", try_case(path; old=true, kw...)); flush(stdout)
end
