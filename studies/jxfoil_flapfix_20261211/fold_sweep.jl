# D-1 fix study (11 Dec 2026): fold scan of deflect_flap, the default closing side (close = :legacy) against close = :intersect.
#   julia --startup-file=no --threads=1 --project=<worktree JXfoil> fold_sweep.jl
# 7 sections (the battery's three files; naca4_airfoil 0012, 2412, 4412, 0018) x both arcs x hinges 0.60..0.85 (step 0.05) x
# deflections -30..30 deg (step 1). Fold tests of common.jl: x reversal along either surface within 0.15 chord of the hinge line,
# self-intersection of the closed outline, duplicate nodes. For the default with arc = :xfoil also: whether the closing side was
# left uncut (the hinge-line surface point still in the outline: no crossing found), and the largest distance of its closing-side
# nodes near the hinge from the close = :intersect outline (the notch, where there is no fold).
# Writes out/fold_sweep.txt.
using JXfoil, Printf
include(joinpath(@__DIR__, "common.jl"))
secs = sections(); hinges = 0.60:0.05:0.85; defls = [d for d in -30.0:1.0:30.0 if d != 0]
io = open(joinpath(HERE_FF, "out", "fold_sweep.txt"), "w")
pr(s) = (println(s); println(io, s))
pr("fold scan: x reversal within 0.15 of the hinge line, self-intersection, duplicate nodes; hinges 0.60..0.85, deflections -30..30 (step 1)")
pr("section | arc | close | outlines | folded | min x step | folded at (hinge: deflections)")
total = Dict{Symbol,Int}(:legacy => 0, :intersect => 0); nout = 0
uncut = Dict{String,Vector{Tuple{Float64,Float64,Float64}}}()
for (lab, af) in secs, arc in (:xfoil, :inscribed), cl in (:legacy, :intersect)
    folds = Dict{Float64,Vector{Int}}(); nf = 0; ms = Inf; n = 0
    for xh in hinges, d in defls
        f = deflect_flap(af, xh, d; arc = arc, close = cl); r = fold_report(f, xh); n += 1; global nout += 1
        ms = min(ms, r.minstep)
        r.ok || (nf += 1; push!(get!(folds, xh, Int[]), Int(d)))
        if arc === :xfoil && cl === :legacy                   # was the closing side left uncut? how far from the XFOIL-type cut?
            x = af.x; ile = argmin(x); xs = d < 0 ? x[ile:-1:1] : x[ile:end]; ys = d < 0 ? af.y[ile:-1:1] : af.y[ile:end]
            yhs = JXfoil._surface_y_at(xs, ys, xh)
            if any(f.x[k] == xh && f.y[k] == yhs for k in eachindex(f.x))
                g = deflect_flap(af, xh, d; arc = arc, close = :intersect); jh = flap_hinge(af, xh)
                sel = d < 0 ? ((px, py) -> py > jh[2] && abs(px - xh) < 0.06) : ((px, py) -> py < jh[2] && abs(px - xh) < 0.06)
                dn = max(directed(collect(f.x), collect(f.y), collect(g.x), collect(g.y); sel = sel)[1],
                         directed(collect(g.x), collect(g.y), collect(f.x), collect(f.y); sel = sel)[1])
                push!(get!(uncut, lab, Tuple{Float64,Float64,Float64}[]), (xh, d, dn))
            end
        end
    end
    total[cl] += nf
    fl = join([@sprintf("%.2f: %s", xh, join(folds[xh], " ")) for xh in sort(collect(keys(folds)))], "; ")
    pr(@sprintf("%-9s | %-9s | %-9s | %d | %d | %+.2e | %s", lab, arc, cl, n, nf, ms, isempty(fl) ? "none" : fl))
end
pr(@sprintf("total folded outlines: default %d, close = :intersect %d (of %d each)", total[:legacy], total[:intersect], nout ÷ 2))
pr("\nthe default with arc = :xfoil: closing side left uncut (no crossing found), and the largest distance to the close = :intersect outline near the hinge")
for (lab, _) in secs
    v = get(uncut, lab, Tuple{Float64,Float64,Float64}[])
    pr(@sprintf("  %-9s uncut in %d of %d outlines; distance to the XFOIL-type cut: max %.2e, median %.2e",
                lab, length(v), length(hinges) * length(defls), isempty(v) ? 0.0 : maximum(last.(v)), isempty(v) ? 0.0 : sort(last.(v))[(length(v) + 1) ÷ 2]))
    for xh in hinges
        vu = sort([Int(q[2]) for q in v if q[1] == xh])
        pr(@sprintf("      hinge %.2f: uncut at %s", xh, isempty(vu) ? "none" : join(vu, " ")))
    end
end
close(io)
