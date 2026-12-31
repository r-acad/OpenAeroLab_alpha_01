# JXfoil's point commands (stage 5c: refine_corners, scale_y_linear, halve_points) against the XFOIL executable's saved sections
# (xfoil_gdes.sh and xfoil_point.sh -> point/x_<tag>.dat). Cases in cases_point.txt. Writes point/j_<tag>.dat and prints, per
# case, the number of points, the largest coordinate gaps and how many coordinates equal XFOIL's seven printed digits.
#   julia --startup-file=no --project=<worktree JXfoil> battery_point.jl [point_tools.jl, if the package does not have it yet]
using JXfoil, Printf
isdefined(JXfoil, :refine_corners) || Base.include(JXfoil, ARGS[1])
const J = JXfoil
here = @__DIR__
function readxy(p)
    x = Float64[]; y = Float64[]
    for l in readlines(p)[2:end]; t = split(l); length(t) == 2 || continue; push!(x, parse(Float64, t[1])); push!(y, parse(Float64, t[2])); end
    x, y
end
sig7(v) = v == 0 ? 0.0 : round(v; sigdigits=7)                     # XFOIL's G15.7
tot = Ref(0); eq = Ref(0); gx = Ref(0.0); gy = Ref(0.0); bad = String[]
for l in eachline(joinpath(here, "cases_point.txt"))
    (isempty(strip(l)) || startswith(l, "#")) && continue
    tag, kind, sec, arg = split(l, '|')
    af = load_airfoil(joinpath(here, sec)); note = ""
    if kind == "CADD"
        if arg == "DEFAULT"
            r = J.refine_corners(af)
        else
            t = split(arg, ';'); r = J.refine_corners(af; atol = parse(Float64, t[1]), spline = t[2] == "1" ? :uniform : :arclength, xlimits = (parse(Float64, t[3]), parse(Float64, t[4])))
        end
        res = r.airfoil; note = @sprintf(" (%d added; largest corner angle now %.3f)", r.added, corner_angles(res).amax)
    elseif kind == "LINS"
        t = parse.(Float64, split(arg, ';')); res = J.scale_y_linear(af, t...)
    else
        res = J.halve_points(af)
    end
    open(joinpath(here, "point", "j_$tag.dat"), "w") do io; println(io, res.name); for i in eachindex(res.x); @printf(io, "%15.7e %15.7e\n", res.x[i], res.y[i]); end; end
    x, y = readxy(joinpath(here, "point", "x_$tag.dat"))
    if length(x) != length(res.x)
        @printf("%-14s points %d against XFOIL's %d: NOT COMPARED%s\n", tag, length(res.x), length(x), note); push!(bad, String(tag)); continue
    end
    dx = maximum(abs.(res.x .- x)); dy = maximum(abs.(res.y .- y)); n = 2 * length(x)
    k = count(i -> sig7(res.x[i]) == x[i], eachindex(x)) + count(i -> sig7(res.y[i]) == y[i], eachindex(y))
    tot[] += n; eq[] += k; gx[] = max(gx[], dx); gy[] = max(gy[], dy)
    @printf("%-14s %3d points, largest gap x %.1e y %.1e; %3d of %3d coordinates equal to XFOIL's seven digits%s\n", tag, length(x), dx, dy, k, n, note)
end
@printf("\n%d coordinates, %d equal to XFOIL's seven digits; largest gap x %.1e y %.1e%s\n", tot[], eq[], gx[], gy[], isempty(bad) ? "" : "; not compared: " * join(bad, ", "))
