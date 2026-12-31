# JXfoil's NACA 5-digit sections and repanelling (stage 5b) against the XFOIL executable's saved sections (xfoil_pane.sh ->
# pane/x_<tag>.dat). Cases in cases_pane.txt. Writes pane/j_<tag>.dat and prints, per case, the number of points, the largest
# coordinate gaps and how many coordinates equal XFOIL's seven printed digits.
#   julia --startup-file=no --project=<worktree JXfoil> battery_pane.jl
using JXfoil, Printf
here = @__DIR__
function readxy(p)
    x = Float64[]; y = Float64[]
    for l in readlines(p)[2:end]; t = split(l); length(t) == 2 || continue; push!(x, parse(Float64, t[1])); push!(y, parse(Float64, t[2])); end
    x, y
end
sig7(v) = v == 0 ? 0.0 : round(v; sigdigits=7)                     # XFOIL's G15.7
tot = Ref(0); eq = Ref(0); gx = Ref(0.0); gy = Ref(0.0); gt = Ref(0.0); gn = Ref(0.0); bad = String[]
for l in eachline(joinpath(here, "cases_pane.txt"))
    (isempty(strip(l)) || startswith(l, "#")) && continue
    tag, kind, arg, cmds = split(l, '|')
    if kind == "NACA"
        af = parse(Int, arg) > 9999 ? xfoil_naca5_airfoil(parse(Int, arg)) : xfoil_naca4_airfoil(parse(Int, arg))   # 4 digits: the generator that was already in the package (control)
    else
        kw = Dict{Symbol,Any}()
        for c in split(cmds, ';'; keepempty=false)
            t = split(c)
            t[1] == "N" && (kw[:npan] = parse(Int, t[2])); t[1] == "P" && (kw[:cvpar] = parse(Float64, t[2])); t[1] == "T" && (kw[:cterat] = parse(Float64, t[2]))
            t[1] == "R" && (kw[:ctrrat] = parse(Float64, t[2]))
            t[1] == "XT" && (kw[:xsref1] = parse(Float64, t[2]); kw[:xsref2] = parse(Float64, t[3])); t[1] == "XB" && (kw[:xpref1] = parse(Float64, t[2]); kw[:xpref2] = parse(Float64, t[3]))
        end
        af = repanel_airfoil(load_airfoil(joinpath(here, arg)); kw...)
    end
    open(joinpath(here, "pane", "j_$tag.dat"), "w") do io; println(io, af.name); for i in eachindex(af.x); @printf(io, "%15.7e %15.7e\n", af.x[i], af.y[i]); end; end
    x, y = readxy(joinpath(here, "pane", "x_$tag.dat"))
    if length(x) != length(af.x)
        @printf("%-12s points %d against XFOIL's %d: NOT COMPARED\n", tag, length(af.x), length(x)); push!(bad, String(tag)); continue
    end
    dx = maximum(abs.(af.x .- x)); dy = maximum(abs.(af.y .- y)); n = 2 * length(x)
    k = count(i -> sig7(af.x[i]) == x[i], eachindex(x)) + count(i -> sig7(af.y[i]) == y[i], eachindex(y))
    tot[] += n; eq[] += k; gx[] = max(gx[], dx); gy[] = max(gy[], dy)
    # the gap split along the outline and normal to it (tangent from the neighbours)
    m = length(x); ts = 0.0; ns = 0.0
    for i in 1:m
        i0 = max(i - 1, 1); i1 = min(i + 1, m); tx = x[i1] - x[i0]; ty = y[i1] - y[i0]; tn = hypot(tx, ty); tx /= tn; ty /= tn
        ex = af.x[i] - x[i]; ey = af.y[i] - y[i]; ts = max(ts, abs(ex * tx + ey * ty)); ns = max(ns, abs(ex * ty - ey * tx))
    end
    gt[] = max(gt[], ts); gn[] = max(gn[], ns)
    @printf("along the outline %.1e, normal to it %.1e | ", ts, ns)
    @printf("%-12s %3d points, largest gap x %.1e y %.1e; %3d of %3d coordinates equal to XFOIL's seven digits\n", tag, length(x), dx, dy, k, n)
end
@printf("\n%d coordinates, %d equal to XFOIL's seven digits; largest gap x %.1e y %.1e%s\n", tot[], eq[], gx[], gy[], isempty(bad) ? "" : "; not compared: " * join(bad, ", "))
@printf("largest gap along the outline %.1e, normal to it %.1e\n", gt[], gn[])
