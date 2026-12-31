# F8 (b) of the review (11 Dec 2026): with arc = :inscribed, how far apart are close = :legacy and close = :intersect, for merge 0
# and merge > 0? The distance between the two outlines (both directions, every node to the other polyline), overall and per
# section. Sections: the study's 7 and the reviewer's 10; hinges 0.30..0.95; deflections +-1..30 (step 1) and +-45.
#   julia --startup-file=no --threads=1 --project=<JXfoil> merge_inscribed.jl      (writes out/merge_inscribed.txt)
using JXfoil, Printf
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(PRIV_FF, "TEMP_DELETEABLE", "review_flapfix_20261211", "rev_sections.jl"))
io = open(joinpath(HERE_FF, "out", "merge_inscribed.txt"), "w"); pr(s) = (println(s); println(io, s); flush(io))
"Largest distance from a node of one outline to the polyline of the other, both ways."
function hdist(f, g)
    d1(a, b) = maximum(begin
            best = Inf
            for k in 1:length(b.x)-1
                ax, ay, bx, by = b.x[k], b.y[k], b.x[k+1], b.y[k+1]; l2 = (bx - ax)^2 + (by - ay)^2
                t = l2 > 0 ? clamp(((a.x[q] - ax) * (bx - ax) + (a.y[q] - ay) * (by - ay)) / l2, 0.0, 1.0) : 0.0
                best = min(best, hypot(a.x[q] - ax - t * (bx - ax), a.y[q] - ay - t * (by - ay)))
            end
            best
        end for q in eachindex(a.x))
    max(d1(f, g), d1(g, f))
end
secs = vcat(sections(), rev_sections()); defl = vcat(-45.0, -30.0:1.0:-1.0, 1.0:1.0:30.0, 45.0)
pr("arc = :inscribed, close = :legacy against close = :intersect: $(length(secs)) sections x hinges 0.30..0.95 x $(length(defl)) deflections")
for mg in (0.0, 0.05, 0.1, 0.2)
    worst = (0.0, ""); nsame = 0; ndiffn = 0; n = 0; nerr = 0; persec = Dict{String,Float64}()
    for (lab, af) in secs, xh in 0.30:0.05:0.95, d in defl
        f, g = try (deflect_flap(af, xh, d; arc = :inscribed, merge = mg), deflect_flap(af, xh, d; arc = :inscribed, merge = mg, close = :intersect)) catch e; nerr += 1; continue end
        n += 1; length(f.x) == length(g.x) ? (nsame += 1) : (ndiffn += 1)
        h = hdist(f, g)                                                       # geometric: node to polyline, both ways
        h > worst[1] && (worst = (h, @sprintf("%s xh=%.2f d=%+g", lab, xh, d))); persec[lab] = max(get(persec, lab, 0.0), h)
    end
    pr(@sprintf("  merge %.2f: %d outlines (%d with errors in either mode), node counts equal in %d, different in %d; largest distance %.2e (%s)",
                mg, n, nerr, nsame, ndiffn, worst[1], worst[2]))
    mg > 0 && pr("    largest per section (nodes): " * join([@sprintf("%s (%d) %.1e", lab, length(af.x), persec[lab]) for (lab, af) in secs], ", "))
end
close(io)
