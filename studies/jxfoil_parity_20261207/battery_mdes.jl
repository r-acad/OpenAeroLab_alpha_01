# JXfoil's full-inverse design (stage 6, XFOIL's MDES) against the XFOIL executable. Cases in cases_mdes.txt.
#   julia --startup-file=no --project=<worktree JXfoil> battery_mdes.jl prepare [full_inverse.jl]   writes the speed files mdes/q_<tag>.txt of the READ cases
#   bash battery_mdes_xf.sh                                                                         runs XFOIL (xfoil_mdes.sh) -> mdes/x_<tag>.dat, .cn, battery_mdes_xf.txt
#   julia --startup-file=no --project=<worktree JXfoil> battery_mdes.jl compare [full_inverse.jl]   JXfoil's results mdes/j_<tag>.dat and the comparison
# (the file argument only while the package does not have the functions yet)
using JXfoil, Printf
isdefined(JXfoil, :full_inverse) || Base.include(JXfoil, ARGS[2])
const J = JXfoil
here = @__DIR__; mode = ARGS[1]
rule(s, q, name) = name == "bump" ? [q[i] * (1 + (q[i] > 0 ? 0.05 * exp(-((s[i] - 0.25) / 0.08)^2) : 0.0)) for i in eachindex(q)] :
                   name == "aft" ? [q[i] * (1 - (q[i] < 0 ? 0.04 * exp(-((s[i] - 0.85) / 0.06)^2) : 0.0)) for i in eachindex(q)] : error("rule $name")
function readxy(p)
    v = [parse.(Float64, split(l)) for l in readlines(p)[2:end] if length(split(l)) == 2]; first.(v), last.(v)
end
xfl = isfile(joinpath(here, "battery_mdes_xf.txt")) ? readlines(joinpath(here, "battery_mdes_xf.txt")) : String[]
function xfoil_lines(tag)                                           # the lines XFOIL printed for a case
    i = findfirst(==("== " * tag), xfl); i === nothing && return String[]
    j = findnext(l -> startswith(l, "== "), xfl, i + 1); xfl[(i + 1):(j === nothing ? length(xfl) : j - 1)]
end
gx = Ref(0.0); gcn = Ref(0.0); gcl = Ref(0.0); ncase = Ref(0); nfail = Ref(0)
for l in eachline(joinpath(here, "cases_mdes.txt"))
    (isempty(strip(l)) || startswith(l, "#")) && continue
    tag, sec, alpha, ops = split(l, '|'); af = load_airfoil(joinpath(here, sec))
    m = J.full_inverse(af; alpha = parse(Float64, alpha)); passes = m.passes; cl0 = m.cl
    last = nothing; qs = Union{Nothing,String}[]
    for op in split(ops, ';')
        t = split(op)
        if t[1] == "EXEC"; last = J.inverse_airfoil!(m)
        elseif t[1] == "TGAP"; J.set_inverse_te!(m; gap = (parse(Float64, t[2]), parse(Float64, t[3])))
        elseif t[1] == "TANG"; J.set_inverse_te!(m; angle = parse(Float64, t[2]))
        elseif t[1] == "FILT"; J.filter_inverse_speed!(m); push!(qs, @sprintf("alpha = %.4f CL = %.6f", rad2deg(m.alpha), m.cl))
        elseif t[1] == "SYMM"; J.symmetric_inverse_speed!(m)
        elseif t[1] == "AQ"; J.set_inverse_alpha!(m; alpha = parse(Float64, t[2]))
        elseif t[1] == "CQ"; J.set_inverse_alpha!(m; cl = parse(Float64, t[2]))
        elseif t[1] == "PERT"; J.perturb_inverse_coefficient!(m, parse(Int, t[2]), complex(parse(Float64, t[3]), parse(Float64, t[4]))); last = J.inverse_airfoil!(m)
        elseif t[1] == "READ"
            qn = rule(m.s, m.q, t[2])
            if mode == "prepare"
                open(joinpath(here, "mdes", "q_$tag.txt"), "w") do io; for i in m.nc:-1:1; @printf(io, "%.10f %.10f\n", 1 - m.s[i], qn[i]); end; end
                println("wrote mdes/q_$tag.txt")
            end
            J.set_inverse_speed!(m, qn); push!(qs, nothing)             # XFOIL prints the lift of the file's speed here: not compared
        else error("command $op") end
    end
    mode == "prepare" && continue
    ncase[] += 1
    msg = @sprintf("%-15s passes %2d, C_L at the start %.6f", tag, passes, cl0)
    xl = xfoil_lines(tag)
    px = count(x -> occursin("mapping passes", x), xl) == 1 ? parse(Int, split(xl[findfirst(x -> occursin("mapping passes", x), xl)])[end]) : -1
    cx = (i = findfirst(x -> occursin("Current Q operating condition", x), xl); i === nothing ? NaN : parse(Float64, split(xl[i])[end]))
    msg *= @sprintf(" (XFOIL %d, %.4f)", px, cx)
    ok = abs(px - passes) <= 1 && abs(cx - cl0) < 6e-5
    xq = [x for x in xl if occursin("Qspec 1 :", x)]                # one per FILT
    for (k, x) in enumerate(xq)
        (k > length(qs) || qs[k] === nothing) && continue
        t = split(x); ax = parse(Float64, t[6]); clx = parse(Float64, t[9]); tj = split(qs[k]); aj = parse(Float64, tj[3]); clj = parse(Float64, tj[6])
        gcl[] = max(gcl[], abs(clx - clj)); ok &= abs(ax - aj) < 2e-4 && abs(clx - clj) < 5e-5
        msg *= @sprintf("; Qspec after filter %d: alpha %.4f C_L %.6f (XFOIL %.4f %.6f)", k, aj, clj, ax, clx)
    end
    cnf = joinpath(here, "mdes", "x_$tag.cn")
    if isfile(cnf)
        c = [parse.(Float64, split(x)) for x in readlines(cnf)]
        d = maximum(abs(complex(c[k + 1][2], c[k + 1][3]) - m.cn[k + 1]) for k in 0:m.mc); gcn[] = max(gcn[], d); ok &= d < 3e-5
        msg *= @sprintf("; coefficients within %.1e", d)
    else
        ok = false; msg *= "; NO COEFFICIENT FILE"
    end
    if last !== nothing
        open(joinpath(here, "mdes", "j_$tag.dat"), "w") do io; println(io, last.name); for i in eachindex(last.x); @printf(io, "%15.7e %15.7e\n", last.x[i], last.y[i]); end; end
        x, y = readxy(joinpath(here, "mdes", "x_$tag.dat"))
        if length(x) == length(last.x)
            d = max(maximum(abs.(last.x .- x)), maximum(abs.(last.y .- y))); gx[] = max(gx[], d); ok &= d < 2e-5
            g = geometry_parameters(last)
            msg *= @sprintf("; %d points within %.1e; thickness %.5f camber %.5f, gap %.5f %.5f, converged %s", length(x), d, g.thickness, g.camber, last.x[1] - last.x[end], last.y[1] - last.y[end], m.converged)
        else
            ok = false; msg *= @sprintf("; POINTS %d against XFOIL's %d", length(last.x), length(x))
        end
    end
    ok || (nfail[] += 1)
    println(ok ? "ok   " : "DIFF ", msg)
end
mode == "compare" && @printf("\n%d cases, %d outside the tolerances (passes within one, start C_L 6e-5, Qspec C_L 5e-5 and incidence 2e-4 deg, coefficients 3e-5, coordinates 2e-5); largest gaps: coordinates %.1e, coefficients %.1e, Qspec C_L %.1e\n", ncase[], nfail[], gx[], gcn[], gcl[])
