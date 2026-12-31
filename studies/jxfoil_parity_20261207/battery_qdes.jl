# JXfoil's mixed-inverse design (stage 7, XFOIL's QDES) against the XFOIL executable (test harness build). Cases in cases_qdes.txt.
#   julia --startup-file=no --project=<worktree JXfoil> battery_qdes.jl prepare    writes the speed files qdes/q_<tag>.txt
#   bash battery_qdes_xf.sh                                                        runs XFOIL (xfoil_qdes.sh) -> qdes/x_<tag>.dum, battery_qdes_xf.txt
#   julia --startup-file=no --project=<worktree JXfoil> battery_qdes.jl compare    JXfoil's results qdes/j_<tag>.dum and the comparison
# Both codes read the same prescribed speed (the file), made from JXfoil's own analysis speed and the case's rule.
using JXfoil, Printf
const J = JXfoil
here = @__DIR__; mode = ARGS[1]
function rule(q, i1, i2, name)
    t = split(name, ':'); a = length(t) > 1 ? parse(Float64, t[2]) : 0.0
    f(i) = (u = (i - i1) / (i2 - i1); t[1] == "same" ? 1.0 : t[1] == "bump" ? 1 + a * sin(pi * u)^2 : t[1] == "ramp" ? 1 + a * u :
            t[1] == "wiggle" ? 1 + a * (isodd(i) ? -1 : 1) * sin(pi * u)^2 : error("rule $name"))
    [i1 <= i <= i2 ? q[i] * f(i) : q[i] for i in eachindex(q)]
end
function readdum(p)
    L = readlines(p); h = parse.(Float64, split(L[1])); v = [parse.(Float64, split(l)) for l in L[2:end]]
    (; n = Int(h[1]), psio = h[2], qdof = h[3:6], x = [r[2] for r in v], y = [r[3] for r in v], gam = [r[4] for r in v], qspec = [r[5] for r in v])
end
xfl = isfile(joinpath(here, "battery_qdes_xf.txt")) ? readlines(joinpath(here, "battery_qdes_xf.txt")) : String[]
function xfoil_lines(tag)
    i = findfirst(==("== " * tag), xfl); i === nothing && return String[]
    j = findnext(l -> startswith(l, "== "), xfl, i + 1); xfl[(i + 1):(j === nothing ? length(xfl) : j - 1)]
end
ncase = Ref(0); nfail = Ref(0); gxy = Ref(0.0); gq = Ref(0.0); gdof = Ref(0.0); grel = Ref(0.0); gxyc = Ref(0.0); gdofc = Ref(0.0); gout = Ref(0.0)
for l in eachline(joinpath(here, "cases_qdes.txt"))
    (isempty(strip(l)) || startswith(l, "#")) && continue
    tag, sec, alpha, mach, s1, s2, rl, ops = split(l, '|'); i1 = parse(Int, s1); i2 = parse(Int, s2)
    af = load_airfoil(joinpath(here, sec))
    m = J.mixed_inverse(af; alpha = parse(Float64, alpha), mach = parse(Float64, mach))
    J.set_mixed_segment!(m, i1, i2)
    x0 = copy(m.x); y0 = copy(m.y); cl0 = m.cl
    qn = rule(J.mixed_speed(m).q, i1, i2, rl)
    if mode == "prepare"
        open(joinpath(here, "qdes", "q_$tag.txt"), "w") do io; for v in qn; @printf(io, "%.9f\n", v); end; end
        println("wrote qdes/q_$tag.txt"); continue
    end
    diverged = false; slope = true; hist = String[]                 # XFOIL starts with the slope matching on
    for op in split(ops, ';')
        t = split(op)
        if t[1] == "QREA"; J.set_mixed_speed!(m, qn)
        elseif t[1] == "SMOO"; J.smooth_mixed_speed!(m; slope)
        elseif t[1] == "SLOP"; slope = !slope
        elseif t[1] == "CPXX"; m.cpxx = !m.cpxx
        elseif t[1] == "EXEC"
            try
                J.mixed_airfoil!(m; iterations = parse(Int, t[2]))
                push!(hist, @sprintf("%d iteration%s%s", m.iterations, m.iterations == 1 ? "" : "s", m.converged ? "" : " (not converged)"))
            catch e
                e isa ErrorException || rethrow()
                diverged = true; push!(hist, "DIVERGED at iteration $(m.iterations), section put back")
            end
        elseif t[1] == "REST"; J.restore_mixed_airfoil!(m)
        elseif t[1] == "QSET"; J.reset_mixed_speed!(m)
        else error("command $op") end
    end
    open(joinpath(here, "qdes", "j_$tag.dum"), "w") do io
        @printf(io, "%6d%17.9e%17.9e%17.9e%17.9e%17.9e\n", length(m.x), m.psio, m.qdof...)
        for i in eachindex(m.x); @printf(io, "%6d%17.9e%17.9e%17.9e%17.9e\n", i, m.x[i], m.y[i], m.gam[i], m.qspec[i]); end
    end
    ncase[] += 1
    move = maximum(hypot.(m.x .- x0, m.y .- y0))
    msg = @sprintf("%-15s nodes %3d, segment %3d-%3d, %s; largest node movement %.2e; C_L %.5f -> %.5f; free parameters %s",
                   tag, length(m.x), i1, i2, join(hist, ", "), move, cl0, m.cl, join([@sprintf("%+.5f", v) for v in m.qdof], " "))
    p = joinpath(here, "qdes", "x_$tag.dum"); xl = xfoil_lines(tag)
    dn = [abs(parse(Float64, replace(split(split(s, "dNmax =")[2])[1], "E" => "e"))) for s in xl if occursin("dNmax =", s)]
    xdiv = !isfile(p) || any(>(0.5), dn)
    if diverged || xdiv
        both = diverged && xdiv; both || (nfail[] += 1)
        println(msg, "\n                XFOIL: ", xdiv ? @sprintf("diverges too (its last node movement %.1e chords)", isempty(dn) ? NaN : dn[end]) : "does not diverge",
                both ? ": ok (the same behaviour)" : ": FAIL"); continue
    end
    x = readdum(p)
    xit = length(dn); xconv = count(s -> occursin("New current airfoil", s), xl)
    dxy = maximum(hypot.(m.x .- x.x, m.y .- x.y)); n = length(m.x)
    rest = occursin("REST", ops)                                    # after REST XFOIL keeps the design's speeds and parameters: only the nodes compare
    dg = rest ? NaN : maximum(abs.(m.gam .- x.gam)); dgi = rest ? NaN : maximum(abs.(m.gam[6:(n - 5)] .- x.gam[6:(n - 5)]))
    dgs = rest ? NaN : maximum(abs.(m.gam[i1:i2] .- x.gam[i1:i2]))
    ddof = rest ? NaN : maximum(abs.(m.qdof .- x.qdof)); dqs = maximum(abs.(m.qspec[i1:i2] .- x.qspec[i1:i2]))
    xmove = maximum(hypot.(x.x .- x0, x.y .- y0))
    # wider bounds where XFOIL's single precision is amplified (qdes_single_precision.txt, qdes_cpxx_sensitivity.txt): with the end
    # constraints, and for a segment that ends within two nodes of a sharp trailing edge
    sharp = hypot(x0[1] - x0[n], y0[1] - y0[n]) < 1.0e-4
    cp = m.cpxx || (sharp && (i1 <= 3 || i2 >= n - 2))
    bxy, bgs, bdof = cp ? (1.5e-4, 2.0e-3, 4.0e-3) : (2.0e-5, 5.0e-4, 5.0e-4)
    bq = occursin("QSET", ops) ? bgs : 2.0e-6                       # after QSET each code prescribes its own speed
    ok = dxy < bxy && (rest || (dg < 1.5e-2 && dgs < bgs && ddof < bdof)) && dqs < bq
    if cp
        gxyc[] = max(gxyc[], dxy); rest || (gdofc[] = max(gdofc[], ddof))
    else
        gxy[] = max(gxy[], dxy); rest || (gq[] = max(gq[], dgs); gdof[] = max(gdof[], ddof)); move > 1e-4 && (grel[] = max(grel[], dxy / move))
    end
    rest || (gout[] = max(gout[], dg))
    msg *= @sprintf("\n                XFOIL: %d iteration lines, %d converged message%s, movement %.2e, free parameters %s", xit, xconv, xconv == 1 ? "" : "s", xmove, join([@sprintf("%+.5f", v) for v in x.qdof], " "))
    msg *= @sprintf("\n                differences: nodes %.1e (%.2f %% of the movement); speed on the segment %.1e, anywhere %.1e (%.1e without the five nodes at each trailing-edge end); free parameters %.1e; prescribed speed %.1e: %s",
                    dxy, move > 1e-6 ? 100 * dxy / move : 0.0, dgs, dg, dgi, ddof, dqs, ok ? "ok" : "FAIL")
    ok || (nfail[] += 1)
    println(msg)
end
mode == "compare" && @printf("\n%d cases, %d failures\nbounds: nodes 2e-5, speed on the segment 5e-4, free parameters 5e-4 (with the end constraints, or a segment ending within two nodes of a sharp trailing edge: 1.5e-4, 2e-3, 4e-3, see qdes_single_precision.txt); speed anywhere 1.5e-2 (XFOIL's single-precision round-off, qdes_roundoff.txt); prescribed speed 2e-6 (after QSET, where each code prescribes its own speed: the speed bound)\nstandard cases: largest node difference %.1e (at most %.2f %% of a design's movement), speed on a segment %.1e, free parameter %.1e\nwider-bound cases: largest node difference %.1e, free parameter %.1e\nlargest speed difference anywhere %.1e\n",
                             ncase[], nfail[], gxy[], 100 * grel[], gq[], gdof[], gxyc[], gdofc[], gout[])
