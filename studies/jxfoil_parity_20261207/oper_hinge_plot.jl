# Picture of stages 3 and 4 (7 Dec 2026): (a) fixed lift: the incidence JXfoil finds minus XFOIL's, per point of battery_oper
# (the fixed-lift lines, viscous and inviscid); (b) hinge moment: JXfoil against XFOIL's FMOM for the cases of battery_hinge, with
# XFOIL's own sum and with the integral over the flap's outer surface.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil oper_hinge_plot.jl
using CairoMakie, Printf
ink = "#0b0b0b"; surface = "#fcfcfb"; gridc = "#e4e3df"; cols = Dict("n12jx" => "#2a78d6", "n66" => "#e34948", "c9" => "#1f9d74")
names = Dict("n12jx" => "NACA 0012", "n66" => "NACA 66-series, 12 %", "c9" => "66-series (mod), 9 %")
function blocks(file)
    out = Tuple{Vector{String},Vector{String}}[]
    for l in eachline(joinpath(@__DIR__, file))
        startswith(l, "#") ? push!(out, (split(l)[2:end], String[])) : (isempty(strip(l)) || push!(out[end][2], l))
    end
    out
end
num(l, key) = parse(Float64, match(Regex(key * raw"\s+(-?[\d.]+)"), l).captures[1])
X = blocks("battery_oper_xf.txt"); J = blocks("battery_oper_jx.txt"); length(X) == length(J) || error("blocks out of step")
pts = NamedTuple[]
for (bx, bj) in zip(X, J)
    bx[1] == bj[1] || error("headers out of step"); bx[1][7] == "C" || continue
    length(bx[2]) == length(bj[2]) || error("points out of step")
    for (lx, lj) in zip(bx[2], bj[2])
        occursin("NOT CONVERGED", lx) && continue
        push!(pts, (sec = bx[1][1], inv = bx[1][2] == "0", da = num(lj, "a") - num(lx, "a"), flag = occursin("NOT CONVERGED", lj), cl = num(lx, "CL")))
    end
end
@printf("fixed-lift points: %d (inviscid %d); within 0.001 deg: %d; largest %.3f deg; flagged by JXfoil: %d\n", length(pts), count(p -> p.inv, pts),
    count(p -> abs(p.da) <= 0.00101, pts), maximum(p -> abs(p.da), pts), count(p -> p.flag, pts))
fig = Figure(size=(1500, 640), backgroundcolor=surface, fontsize=17)
axk = (backgroundcolor=surface, xgridcolor=gridc, ygridcolor=gridc, xlabelcolor=ink, ylabelcolor=ink, xticklabelcolor=ink, yticklabelcolor=ink, titlecolor=ink, titlealign=:left)
a1 = Axis(fig[1, 1]; xlabel="fixed-lift point (in the order of the comparison)", ylabel="incidence found, JXfoil minus XFOIL (thousandths of a degree)",
          title="(a) Fixed lift: the incidence for a given lift coefficient", axk...)
hspan!(a1, -1, 1; color=("#6f6f6c", 0.18)); hlines!(a1, [0]; color=ink, linewidth=1)
for sec in ("n12jx", "n66", "c9"), inv in (false, true)
    k = [i for (i, p) in enumerate(pts) if p.sec == sec && p.inv == inv && !p.flag]; isempty(k) && continue
    scatter!(a1, k, [1000 * pts[i].da for i in k]; color=inv ? surface : cols[sec], strokecolor=cols[sec], strokewidth=2, markersize=14,
             marker=inv ? :circle : :circle, label=inv ? nothing : names[sec])
end
kf = [i for (i, p) in enumerate(pts) if p.flag]
isempty(kf) || scatter!(a1, kf, [1000 * pts[i].da for i in kf]; color=surface, strokecolor=cols["n66"], strokewidth=2, markersize=16, marker=:diamond)
text!(a1, 1, 9.3; text="grey band: 0.001 degrees, XFOIL's printed precision. Open circles: inviscid.\nOpen diamonds: flagged by JXfoil as lift not reached (0.0003 and 0.0005 short).\nOutside the band the lift is flat or double-valued in incidence;\nat equal incidence the two programs agree", color=ink, fontsize=13, align=(:left, :top))
ylims!(a1, -10, 10); axislegend(a1; position=:lb, framevisible=false, labelcolor=ink)
H = blocks("battery_hinge_xf.txt"); G = blocks("battery_hinge_jx.txt"); length(H) == length(G) || error("hinge blocks out of step")
xf = Float64[]; jx = Float64[]; js = Float64[]
for (bh, bg) in zip(H, G)
    bh[1] == bg[1] || error("hinge headers out of step")
    push!(xf, num(bh[2][1], "HMOM")); push!(jx, num(bg[2][1], "HMOM")); push!(js, num(bg[2][2], "HMOM"))
end
@printf("hinge cases: %d; largest |JXfoil - XFOIL| in the moment %.1e; XFOIL's sum minus the surface integral: %.1e to %.1e\n", length(xf), maximum(abs.(jx .- xf)), minimum(jx .- js), maximum(jx .- js))
a2 = Axis(fig[1, 2]; xlabel="XFOIL's hinge moment (FMOM), units of q c²", ylabel="JXfoil's hinge moment", title="(b) Flap hinge moment, 14 cases", aspect=DataAspect(), axk...)
lines!(a2, [-0.008, 0.013], [-0.008, 0.013]; color=ink, linewidth=1)
scatter!(a2, xf, js; color=surface, strokecolor="#e34948", strokewidth=2, markersize=14, label="integral over the flap's outer surface")
scatter!(a2, xf, jx; color="#2a78d6", markersize=11, label="XFOIL's own sum (equal to six decimals)")
text!(a2, 0.0125, -0.0075; text="XFOIL's sum counts two pieces of surface twice\nand loads the cuts to the hinge:\n1 to 17 % above the surface integral", color=ink, fontsize=13, align=(:right, :bottom))
xlims!(a2, -0.008, 0.013); ylims!(a2, -0.008, 0.013); axislegend(a2; position=:lt, framevisible=false, labelcolor=ink)
out = joinpath(@__DIR__, "oper_hinge_parity_20261207"); save(out * ".png", fig; px_per_unit=2); println("wrote ", out, ".png")
