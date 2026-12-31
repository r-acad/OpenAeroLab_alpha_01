# Picture of the Mach-number parity (7 Dec 2026): JXfoil (lines; keyword mach) against the XFOIL executable (dots; MACH).
# (a), (b) NACA 0012 (sections/n12.dat), Re 3e6, Ncrit 9, free transition: lift and drag at Mach 0, 0.3, 0.5, 0.7.
# (c) the inviscid surface pressure at 4 deg, Mach 0.3 and 0.5, with the sonic pressure coefficient of Mach 0.5.
# Data: polar_mach_jx.txt (polar_mach_data.jl), polar_mach_xf.txt (xfoil_case.sh), cp_n12_M0?_a4_xf.txt (XFOIL's CPWR).
#   julia --startup-file=no --project=<JXfoil of the worktree> mach_plot.jl
using CairoMakie, JXfoil
ink = "#0b0b0b"; surface = "#fcfcfb"; gridc = "#e4e3df"
machs = ["0.0", "0.3", "0.5", "0.7"]; cols = Dict("0.0" => "#86b6ef", "0.3" => "#3987e5", "0.5" => "#1c5cab", "0.7" => "#0d366b")   # one hue, light to dark
function rows(f)
    out = Dict{String,Vector{NTuple{4,Float64}}}(); m = ""
    for l in eachline(joinpath(@__DIR__, f))
        if startswith(l, "#"); m = string(parse(Float64, split(l)[4])); continue; end
        (startswith(l, "a ") && !occursin("NOT CONVERGED", l)) || continue
        w = split(l); push!(get!(out, m, NTuple{4,Float64}[]), (parse(Float64, w[2]), parse(Float64, w[4]), parse(Float64, w[8]), parse(Float64, w[10])))
    end
    out
end
jx = rows("polar_mach_jx.txt"); xf = rows("polar_mach_xf.txt")
fig = Figure(size=(1500, 580), backgroundcolor=surface, fontsize=17)
axk = (; backgroundcolor=surface, xgridcolor=gridc, ygridcolor=gridc, xlabelcolor=ink, ylabelcolor=ink, xticklabelcolor=ink,
       yticklabelcolor=ink, titlecolor=ink, titlealign=:left)
a1 = Axis(fig[1, 1]; xlabel="incidence (deg)", ylabel="lift coefficient", title="(a) lift, NACA 0012, Re 3e6", xticks=0:1:5, axk...)
a2 = Axis(fig[1, 2]; xlabel="incidence (deg)", ylabel="drag coefficient", title="(b) drag, same polars", xticks=0:1:5, axk...)
for m in machs, (ax, j) in ((a1, 2), (a2, 3))
    lines!(ax, first.(jx[m]), getindex.(jx[m], j); color=cols[m], linewidth=2)
    scatter!(ax, first.(xf[m]), getindex.(xf[m], j); color=cols[m], markersize=11, strokecolor=surface, strokewidth=2)
    text!(ax, jx[m][end][1], jx[m][end][j]; text="Mach " * (m == "0.0" ? "0" : m), color=ink, align=(:left, :center), offset=(9, 0), fontsize=15)
end
xlims!(a1, -0.2, 6.1); xlims!(a2, -0.2, 6.1)
a3 = Axis(fig[1, 3]; xlabel="x / c", ylabel="pressure coefficient (suction upward)", title="(c) inviscid surface pressure, 4 deg", yreversed=true, axk...)
af = load_airfoil(joinpath(@__DIR__, "sections", "n12.dat"))
for (m, tag) in ((0.3, "03"), (0.5, "05"))
    r = solve_inviscid_case(af, 4.0; mach = m); c = cols[string(m)]
    lines!(a3, r.xnode, r.cp; color=c, linewidth=2)
    d = [parse.(Float64, split(l)) for l in eachline(joinpath(@__DIR__, "cp_n12_M$(tag)_a4_xf.txt")) if !startswith(strip(l), "#") && !isempty(strip(l))]
    k = 1:3:length(d); scatter!(a3, first.(d)[k], last.(d)[k]; color=c, markersize=8, strokecolor=surface, strokewidth=1.5)
    i = argmin(r.cp); text!(a3, r.xnode[i], r.cp[i]; text="Mach $m", color=ink, align=(:left, :center), offset=(12, 0), fontsize=15)
end
hlines!(a3, [sonic_cp(0.5)]; color=ink, linestyle=:dash, linewidth=1.2)
text!(a3, 0.98, sonic_cp(0.5); text="sonic at Mach 0.5: the correction holds below this line", color=ink, align=(:right, :bottom), offset=(0, 4), fontsize=15)
xlims!(a3, -0.03, 1.03); ylims!(a3, 1.3, -2.45)
Label(fig[2, 1:3], "Lines: JXfoil. Dots: XFOIL (in a and b only where XFOIL converged; in c every third panel node)."; color=ink, fontsize=15, halign=:left, tellwidth=false)
Label(fig[0, 1:3], "Mach number (Karman-Tsien correction) in JXfoil against the XFOIL executable"; color=ink, fontsize=19, halign=:left)
out = joinpath(@__DIR__, "mach_parity_20261207"); save(out * ".png", fig; px_per_unit=2); println("wrote ", out, ".png")
