# Stage 21: a JXfoil worker for the low-speed maximum-lift constraint of optimize_airfoil.jl. JXfoil (the repository's Julia
# reimplementation of XFOIL, third_party/JXfoil) has its own package environment, so it runs in its own process; the optimiser
# talks to it through files in a folder:
#   request   req_<id>.dat : the outline in XFOIL order (a name line, then x y from the upper trailing edge round the nose);
#             req_<id>.par : one line "reynolds ncrit alpha_first alpha_last alpha_step"
#   result    res_<id>.txt : first line "clmax alpha_at_clmax converged_points status", then one line per incidence
#   the worker claims a request by creating the folder lock_<id> (creating a folder succeeds for one process only; renaming
#   the request was tried first and let two workers take the same request on Windows); it stops when a file "stop" appears
#   (or after `idle` seconds without work, default 3 h). Its process id is appended to pids.txt.
#     julia --startup-file=no --project=<repo>/third_party/JXfoil jx_worker.jl <folder> [worker=1] [idle=10800]
# The maximum lift is read from a sweep of the coupled viscous solver (free transition, incompressible): the converged points,
# the largest lift, and the vertex of the parabola through it and its two neighbours, so that the value changes smoothly with
# the shape. If the largest lift is the last point of the sweep, the sweep is continued upwards (up to 26 deg).
using JXfoil, Printf
include(joinpath(@__DIR__, "jx_equations.jl"))      # (30 Dec 2026) JX_MODEL: XFOIL's equations unless named otherwise
dir = ARGS[1]; kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
wid = get(kv, "worker", "1"); idle = parse(Float64, get(kv, "idle", "10800"))
open(joinpath(dir, "pids.txt"), "a") do io; println(io, getpid()); end
"(4 Dec 2026) Run a file read, retrying for up to 60 s on a SystemError (a just-renamed file can be locked on Windows for a moment)."
function retry_read(f)
    for t in 1:120
        try; return f(); catch e; (e isa SystemError && t < 120) || rethrow(); sleep(0.5); end
    end
end
"""(1 Dec 2026, development notes section 117, opt-in: a sixth field `spike` in the request, default 0 = off) drop a converged point that
stands more than `tol` above BOTH of its converged neighbours at one sweep step on either side (the largest such point first, then
again until none is left). The coupled solver near stall sometimes reports a converged point on a spurious branch: k19's maximum
lift read 1.7346 from 17 deg = 1.733 between 1.554 (16) and 1.615 (18), and the next outlines read 1.62-1.64; with tol 0.05 the
574 logged polars of k19 change in exactly three readings (spikes 0.07-0.13: 1.7551, 1.7346, 1.6408) and nowhere else."""
function despike(ok, da; tol)
    tol > 0 || return ok
    ok = copy(ok)
    while true
        bad = [k for k in 2:length(ok)-1 if ok[k][1] - ok[k-1][1] ≈ da && ok[k+1][1] - ok[k][1] ≈ da &&
                                         ok[k][2] - max(ok[k-1][2], ok[k+1][2]) > tol]
        isempty(bad) && return ok
        deleteat!(ok, bad[argmax([ok[k][2] for k in bad])])
    end
end
"Maximum lift of the airfoil from a polar sweep; returns (clmax, alpha, number of converged points, status, the points)."
function clmax_of(af; re, ncrit, a0, a1, da, spike=0.0)
    pts = Tuple{Float64,Float64,Bool}[]; alphas = collect(a0:da:a1); seedcase = nothing
    while true
        R = solve_coupled_polar_viscal(af, alphas; reynolds=re, ncrit=ncrit, model=JX_MODEL, sweep_anchor=alphas[1])
        # a point counts when the solver reports convergence AND its lift is possible for an airfoil: below the thin-airfoil
        # slope from a zero-lift incidence of -6 deg (a thin cusped section gave "converged" lifts of 2.4 to 2.7 at 15 deg)
        for r in R; push!(pts, (r.alpha_deg, r.cl, r.provenance.converged && isfinite(r.cl) && 0 < r.cl < 0.11 * (r.alpha_deg + 6.0))); end
        ok = despike(sort([(p[1], p[2]) for p in pts if p[3]]), da; tol=spike)
        length(ok) < 3 && return (NaN, NaN, length(ok), "too_few_points", pts)
        k = argmax([p[2] for p in ok])
        (k == length(ok) && ok[end][1] < 26.0 - 1e-9 && ok[end][1] >= maximum(p[1] for p in pts) - 1e-9) || break
        alphas = collect(ok[end][1]+da:da:min(ok[end][1] + 3da, 26.0))      # still rising at the top: continue upwards
        isempty(alphas) && break
    end
    ok = despike(sort([(p[1], p[2]) for p in pts if p[3]]), da; tol=spike); k = argmax([p[2] for p in ok])
    if 1 < k < length(ok) && ok[k+1][1] - ok[k][1] ≈ ok[k][1] - ok[k-1][1]
        h = ok[k][1] - ok[k-1][1]; y1, y2, y3 = ok[k-1][2], ok[k][2], ok[k+1][2]
        c2 = (y1 - 2y2 + y3) / (2h^2); c1 = (y3 - y1) / (2h)                # parabola through the three points about the middle one
        c2 < 0 && return (y2 - c1^2 / (4c2), ok[k][1] - c1 / (2c2), length(ok), "vertex", pts)
    end
    (ok[k][2], ok[k][1], length(ok), k == length(ok) ? "at_the_last_point" : k == 1 ? "at_the_first_point" : "largest_point", pts)
end
"""(2 Dec 2026, development notes section 117; the user: "Add valarezo and implement the plan for leading edge stall sensitivity") The pressure
difference rule of Valarezo and Chin (J. Aircraft 31(1), 103-109, 1994; DOI 10.2514/3.46461): a section reaches its maximum lift when
the difference between the trailing-edge pressure coefficient and the suction peak, dcp = Cp_TE - Cp_min, reaches a critical value that
depends on the Reynolds and Mach numbers (about 13-14 for chord Reynolds numbers of 6e6 and above at low Mach). As in the original
method, the pressures are the inviscid panel solution (JXfoil's, XFOIL's linear-vorticity method on its own paneling); Cp_TE is the mean
of the two trailing-edge nodes. The incidence where dcp reaches dcrit is bracketed on a1 >= alpha >= a0 by steps of da and found by
bisection (to 1e-5 deg), so the value is a smooth function of the shape (no grid of incidences in it); the result is the inviscid lift
there. Returns (cl_pdr, alpha*, evaluations, status, points (alpha, cl, dcp))."""
function pdr_of(af; dcrit, a0=0.0, a1=24.0, da=1.0)
    pts = Tuple{Float64,Float64,Float64}[]
    ev(a) = (r = solve_inviscid_case(af, a); d = (r.cp[1] + r.cp[end]) / 2 - minimum(r.cp); push!(pts, (a, r.cl, d)); (r.cl, d))
    lo = a0; dlo = ev(lo)[2]
    dlo >= dcrit && return (pts[1][2], a0, length(pts), "at_the_first_point", pts)
    hi = NaN
    for a in a0+da:da:a1
        d = ev(a)[2]
        if d >= dcrit; hi = a; break; end
        lo = a
    end
    isnan(hi) && return (NaN, NaN, length(pts), "not_reached", pts)
    while hi - lo > 1e-5
        m = (lo + hi) / 2; ev(m)[2] >= dcrit ? (hi = m) : (lo = m)
    end
    am = (lo + hi) / 2; c = ev(am)
    (c[1], am, length(pts), "bisection", pts)
end
# (2 Dec 2026, development notes section 117) the robust maximum lift and the dual-number stall gradients (request types clmax2 and pdrd)
include(joinpath(@__DIR__, "jx_robust.jl"))
include(joinpath(@__DIR__, "jx_separation.jl"))   # (2 Dec 2026) request type sepd
# compile on a NACA 0012 before taking requests
clmax_of(naca4_airfoil(12); re=3e6, ncrit=9.0, a0=14.0, a1=15.0, da=1.0)
pdr_of(naca4_airfoil(12); dcrit=14.0)
println("worker ", wid, " ready (pid ", getpid(), ")"); flush(stdout)
tlast = time()
while !isfile(joinpath(dir, "stop")) && time() - tlast < idle
    reqs = sort(filter(f -> startswith(f, "req_") && endswith(f, ".dat"), readdir(dir)))
    claimed = nothing
    for f in reqs
        lock = joinpath(dir, "lock_" * f[5:end-4])
        try
            mkdir(lock); claimed = (f, joinpath(dir, f)); break
        catch
        end                                                                  # another worker took it
    end
    if claimed === nothing; sleep(0.5); continue; end
    f, target = claimed; id = f[5:end-4]; t0 = time()
    line = "NaN NaN 0 failed"; pts = Tuple{Float64,Float64,Bool}[]; ppts = Tuple{Float64,Float64,Float64}[]; gline = ""
    try
        pl, af = retry_read(() -> (readline(joinpath(dir, "req_" * id * ".par")), load_airfoil(target)))   # (4 Dec 2026) a just-renamed file can be locked on Windows
        dirf = joinpath(dir, "req_" * id * ".dir")
        if startswith(pl, "clmax2")                                         # (2 Dec 2026) the robust reading, with "grad": its dual gradient
            q = split(pl); pp = parse.(Float64, q[2:8]); dirs = length(q) >= 9 && q[9] == "grad" ? read_dirs(dirf, target, af) : nothing
            c = clmax2_of(af; re=pp[1], ncrit=pp[2], a0=pp[3], a1=pp[4], da=pp[5], tol=pp[6], window=Int(pp[7]), dirs=dirs)
            line = @sprintf("%.8f %.4f %d %s", c[1], c[2], c[3], c[4])
            pts = vcat([(p[1], p[2], true) for p in c[5] if !(p in c[6])], [(p[1], p[2], false) for p in c[6]])
            gline = c[7] === nothing ? "grad " * c[8] : "grad dual " * join([@sprintf("%.10e", v) for v in c[7]], " ")
        elseif startswith(pl, "cpdr")                                       # (2 Dec 2026) the flapped pressure difference rule
            q = split(pl); grad = q[end] == "grad"; dirs = grad ? read_dirs(dirf, target, af) : nothing; pp = parse.(Float64, q[2:5])
            c = ctrl_pdr(af, dirs; dcrit=pp[1], xhinge=pp[2], delta=pp[3], xfront=pp[4])
            line = @sprintf("%.8f %.5f %d %s", c[1], c[2], c[3], c[4])
            gline = c[5] === nothing ? "grad " * c[6] : "grad dual " * join([@sprintf("%.10e", v) for v in c[5]], " ")
        elseif startswith(pl, "ctrlref")                                    # (2 Dec 2026) the seed's control power on one side
            q = split(pl); pp = parse.(Float64, q[2:8])
            c = ctrl_ref(af; re=pp[1], ncrit=pp[2], xhinge=pp[3], delta=pp[4], factor=pp[5], eps=pp[6], side=Int(pp[7]), kind=Symbol(q[9]))
            line = @sprintf("%.8f %.8f %.8f %.4f %s %s %d", c[1], c[2], c[3], c[4], c[5], c[6], c[7])
        elseif startswith(pl, "sepd")                                       # (2 Dec 2026) the off-design separation sensor at fixed lift
            q = split(pl); grad = q[end] == "grad"; dirs = grad ? read_dirs(dirf, target, af) : nothing; pp = parse.(Float64, q[2:5])
            ext = length(q) - grad >= 9                                      # (2 Dec 2026) control deflection, side and measure (ctrl)
            c = ctrl_grad(af, dirs; re=pp[1], ncrit=pp[2], cl=pp[3], eps=pp[4], xhinge=ext ? parse(Float64, q[6]) : 0.0,
                delta=ext ? parse(Float64, q[7]) : 0.0, side=ext ? parse(Int, q[8]) : 1, kind=ext ? Symbol(q[9]) : :fraction)
            line = @sprintf("%.8f %.5f 0 %s", c[1], c[2], c[4])
            gline = c[5] === nothing ? "grad " * c[6] : "grad dual " * join([@sprintf("%.10e", v) for v in c[5]], " ")
        elseif startswith(pl, "pdrd")                                       # (2 Dec 2026) the pressure difference rule and its dual gradient
            pp = parse.(Float64, split(pl)[2:5])
            c = pdr_grad(af, read_dirs(dirf, target, af); dcrit=pp[1], a0=pp[2], a1=pp[3], da=pp[4])
            line = @sprintf("%.8f %.5f %d %s", c[1], c[2], c[3], c[4])
            gline = c[5] === nothing ? "grad " * c[6] : "grad dual " * join([@sprintf("%.10e", v) for v in c[5]], " ")
        elseif startswith(pl, "pdr")                                            # (2 Dec 2026) "pdr <dcrit> <a0> <a1> <da>": the pressure difference rule
            pp = parse.(Float64, split(pl)[2:end])
            c = pdr_of(af; dcrit=pp[1], a0=pp[2], a1=pp[3], da=pp[4])
            line = @sprintf("%.8f %.5f %d %s", c[1], c[2], c[3], c[4]); ppts = c[5]
        else
            par = parse.(Float64, split(pl))
            c = clmax_of(af; re=par[1], ncrit=par[2], a0=par[3], a1=par[4], da=par[5], spike=length(par) >= 6 ? par[6] : 0.0)
            line = @sprintf("%.8f %.4f %d %s", c[1], c[2], c[3], c[4]); pts = c[5]
        end
    catch err
        line = "NaN NaN 0 error:" * replace(first(sprint(showerror, err), 120), ' ' => '_', '\n' => '_')
    end
    tmp = joinpath(dir, "res_" * id * ".tmp")
    open(tmp, "w") do io
        println(io, line)
        isempty(gline) || println(io, gline)
        for p in sort(pts); @printf(io, "%.3f %.6f %d\n", p[1], p[2], p[3] ? 1 : 0); end
        for p in sort(ppts); @printf(io, "%.6f %.6f %.6f\n", p[1], p[2], p[3]); end
    end
    mv(tmp, joinpath(dir, "res_" * id * ".txt"); force=true); rm(target; force=true); rm(joinpath(dir, "req_" * id * ".dir"); force=true); rm(joinpath(dir, "lock_" * id); force=true, recursive=true)
    @printf("worker %s: request %s: %s (%.0f s)\n", wid, id, line, time() - t0); flush(stdout)
    global tlast = time()
end
println("worker ", wid, " stops"); flush(stdout)
