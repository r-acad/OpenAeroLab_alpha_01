# Stage 5 parity battery: JXfoil's geometry tools against XFOIL's GDES commands (and INTE). Reads cases_gdes.txt, the XFOIL
# output battery_gdes_xf.txt and the coordinate files gdes/x_<tag>.dat (run_gdes_xf.sh), applies the same commands with JXfoil,
# writes gdes/j_<tag>.dat and prints, per case, how the printed numbers and the coordinates compare.
#   julia --startup-file=no --project=<JXfoil> battery_gdes.jl [tol]        (tol: the opposite-point tolerance, default XFOIL's 1e-5)
using JXfoil, Printf
const HERE = @__DIR__
tol = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 1.0e-5
load(f) = JXfoil.load_airfoil(joinpath(HERE, f))
function readxy(p)
    x = Float64[]; y = Float64[]
    for l in readlines(p)[2:end]
        t = split(l); length(t) == 2 || continue
        push!(x, parse(Float64, t[1])); push!(y, parse(Float64, t[2]))
    end
    x, y
end
# the numbers JXfoil would print where XFOIL prints, in XFOIL's order: (label, value, skip)
geopar!(out, af) = (g = geometry_parameters(af; tol = tol); nocam = abs(g.camber) < 5e-7;
    push!(out, ("thickness", g.thickness, false), ("x of thickness", g.xthickness, false), ("camber", g.camber, false), ("x of camber", g.xcamber, nocam)))
getmax!(out, af) = (t = thickness_camber(af; tol = tol); nocam = abs(t.camber) < 5e-5;
    push!(out, ("max thickness", t.thickness, false), ("x of max thickness", t.xthickness, false), ("max camber", t.camber, false), ("x of max camber", t.xcamber, nocam)))
function apply(af, cmd, out)
    t = split(cmd); c = t[1]; a = parse.(Float64, t[2:end])
    if c == "TSET"
        getmax!(out, af); af = set_thickness_camber(af; thickness = a[1] == 999 ? nothing : a[1], camber = a[2] == 999 ? nothing : a[2], tol = tol); geopar!(out, af)
    elseif c == "TFAC"
        getmax!(out, af); af = scale_thickness_camber(af; tfac = a[1], cfac = a[2], tol = tol); geopar!(out, af)
    elseif c == "HIGH"
        getmax!(out, af); af = set_highpoints(af; xthickness = a[1], xcamber = a[2], tol = tol); geopar!(out, af)
    elseif c == "LERA"
        af = scale_le_radius(af, a[1]; blend = a[2], tol = tol); geopar!(out, af); push!(out, ("new LE radius", le_radius(af), false))
    elseif c == "TGAP"
        af = set_te_gap(af, a[1]; blend = a[2]); geopar!(out, af)
    elseif c == "ADEG"
        af = rotate_airfoil(af, a[1])
    elseif c == "TRAN"
        af = translate_airfoil(af, a[1], a[2])
    elseif c == "SCAL"
        af = a[1] == 0 ? scale_airfoil(af, a[2]; yfactor = a[3]) : scale_airfoil(af, a[1]); geopar!(out, af)
    elseif c == "DERO"
        push!(out, ("rotation", chord_angle(af), false)); af = derotate_airfoil(af); geopar!(out, af)
    elseif c == "UNIT"
        af = normalize_airfoil(af); geopar!(out, af)
    elseif c == "CANG"
        ca = corner_angles(af); push!(out, ("corner angle", ca.amax, false), ("corner point", ca.imax, false), ("corner x", af.x[ca.imax], false), ("corner y", af.y[ca.imax], false))
    elseif c == "BEND"
        b = bending_properties(af); xb = max(abs(b.xmax - b.xc), abs(b.xmin - b.xc)); yb = max(abs(b.ymax - b.yc), abs(b.ymin - b.yc))
        xbt = max(abs(b.xmax - b.xct), abs(b.xmin - b.xct)); ybt = max(abs(b.ymax - b.yct), abs(b.ymin - b.yct))
        for (l, v) in (("area", b.area), ("slen", b.slen), ("xc", b.xc), ("max x-xc", b.xmax - b.xc), ("min x-xc", b.xmin - b.xc), ("iyy", b.iyy), ("iyy/(x-xc)", b.iyy / xb),
                       ("yc", b.yc), ("max y-yc", b.ymax - b.yc), ("min y-yc", b.ymin - b.yc), ("ixx", b.ixx), ("ixx/(y-yc)", b.ixx / yb), ("j", b.j),
                       ("skin xc", b.xct), ("skin max x-xc", b.xmax - b.xct), ("skin min x-xc", b.xmin - b.xct), ("skin iyy", b.iyyt), ("skin iyy/(x-xc)", b.iyyt / xbt),
                       ("skin yc", b.yct), ("skin max y-yc", b.ymax - b.yct), ("skin min y-yc", b.ymin - b.yct), ("skin ixx", b.ixxt), ("skin ixx/(y-yc)", b.ixxt / ybt), ("skin j", b.jt))
            push!(out, (l, v, abs(v) < 1e-9))
        end
    else
        error("command ", c)
    end
    return af
end
# XFOIL's printed tokens per case
xf = Dict{String,Vector{String}}(); cur = ""
for l in readlines(joinpath(HERE, "battery_gdes_xf.txt"))
    if startswith(l, "CASE "); global cur = strip(l[6:end]); xf[cur] = String[]; continue; end
    occursin("=", l) || occursin(" by ", l) || continue
    body = occursin(" by ", l) ? split(l, " by ")[2] : join(split(l, "=")[2:end], " ")
    for m in eachmatch(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:E[-+]?\d+)?", body); push!(xf[cur], m.match); end
end
# one unit of the last printed digit of an XFOIL token
function unit(tok)
    if occursin('E', tok)
        m, e = split(tok, 'E'); d = occursin('.', m) ? length(split(m, '.')[2]) : 0; return 10.0^(parse(Int, e) - d)
    end
    return occursin('.', tok) ? 10.0^(-length(split(tok, '.')[2])) : 1.0
end
function compare(tag, out, af)
    toks = get(xf, tag, String[]); n = min(length(toks), length(out)); worst = 0.0; wl = ""; neq = 0; ncmp = 0
    length(toks) == length(out) || @printf("   %s: XFOIL printed %d numbers, JXfoil %d\n", tag, length(toks), length(out))
    for k in 1:n
        (l, v, skip) = out[k]; skip && continue
        u = unit(toks[k]); x = parse(Float64, toks[k]); d = abs(v - x) / u; ncmp += 1
        d <= 0.5000001 && (neq += 1)
        if d > worst; worst = d; wl = @sprintf("%s: XFOIL %s, JXfoil %.8g", l, toks[k], v); end
    end
    p = joinpath(HERE, "gdes", "x_$tag.dat"); dx = dy = NaN; nx = 0
    if isfile(p)
        x, y = readxy(p); nx = length(x)
        if nx == length(af.x)
            dx = maximum(abs.(x .- af.x)); dy = maximum(abs.(y .- af.y))
        end
    end
    open(joinpath(HERE, "gdes", "j_$tag.dat"), "w") do io
        println(io, af.name); for i in eachindex(af.x); @printf(io, " %15.10f %15.10f\n", af.x[i], af.y[i]); end
    end
    @printf("%-13s printed numbers: %2d of %2d equal to XFOIL's digits, largest gap %5.1f units of the last digit%s | points %d/%d, largest coordinate gap x %.1e y %.1e\n",
            tag, neq, ncmp, worst, worst > 0.5 ? " (" * wl * ")" : "", length(af.x), nx, dx, dy)
    return (neq, ncmp, worst, dx, dy)
end
res = []
for l in readlines(joinpath(HERE, "cases_gdes.txt"))
    isempty(strip(l)) && continue
    tag, sec, cmds = split(l, '|'); af = load(sec); out = Tuple{String,Float64,Bool}[]
    geopar!(out, af)                                         # the two lines LOAD prints
    for c in split(cmds, ';'); af = apply(af, c, out); end
    push!(res, compare(tag, out, af))
end
for (tag, f0, f1, fr) in (("inte_a", "sections/n12jx.dat", "sections/n66.dat", 0.4), ("inte_b", "sections/c9.dat", "sections/n66.dat", 0.7),
                          ("inte_c", "sections/n66.dat", "sections/c9.dat", -0.3))
    push!(res, compare(tag, Tuple{String,Float64,Bool}[], interpolate_airfoils(load(f0), load(f1), fr)))
end
@printf("\n%d cases, tol %.0e: %d of %d printed numbers equal to XFOIL's digits; largest coordinate gap x %.1e y %.1e\n", length(res), tol,
        sum(r[1] for r in res), sum(r[2] for r in res), maximum(r[4] for r in res if isfinite(r[4])), maximum(r[5] for r in res if isfinite(r[5])))
