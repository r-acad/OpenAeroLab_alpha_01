# F2 of the review (11 Dec 2026): the pruned crossing search must give the same close = :intersect outline, bit for bit, as the full
# search. Run once with the F1-only package and once with the F1+F2 package; one line per outline (key, node count, SHA-256 of the
# outline's raw IEEE bits, partials included), so the two files must be byte-identical (cmp).
#   julia --startup-file=no --threads=1 --project=<JXfoil> f2_bitwise.jl <out.txt>
# Cases (close = :intersect only; the default path does not reach cut_whole): the study's 7 sections and the reviewer's 10
# (rev_sections.jl) x hinges 0.30..0.95 (step 0.05) x deflections +-0.1, 0.5, 1..30 (step 1), 45, 60, 90, 120 x both arcs x merge 0
# and 0.1; with arc = :xfoil also y/t 0, 0.1, 0.9 and 1 (the hinge on a surface included); dual outlines (3 partials) on a subset;
# the 6019-node RANS seed outline (flap_rans/foils/seed_dense.dat) at +-5, 10, 30 deg, timed. Errors are recorded as such.
using JXfoil, Printf, SHA
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(PRIV_FF, "TEMP_DELETEABLE", "review_flapfix_20261211", "rev_sections.jl"))
out = ARGS[1]
FDm = JXfoil.ForwardDiff
bits(v) = reinterpret(UInt64, Float64.(v))
secs = vcat(sections(), rev_sections())
defl = vcat([0.1, 0.5], collect(1.0:1.0:30.0), [45.0, 60.0, 90.0, 120.0]); defls = vcat(-reverse(defl), defl)
ncase = 0; nerr = 0
open(out, "w") do io
    line(key, n, vs) = (global ncase += 1; println(io, key, " n=", n, " ", bytes2hex(sha256(reinterpret(UInt8, reduce(vcat, vs))))))
    rec(key, f) = line(key, length(f.x), [bits(f.x), bits(f.y)])
    function recd(key, f)
        vx = [FDm.value(v) for v in f.x]; vy = [FDm.value(v) for v in f.y]; vs = [bits(vx), bits(vy)]
        for k in 1:length(FDm.partials(f.x[1])); push!(vs, bits([FDm.partials(v)[k] for v in f.x])); push!(vs, bits([FDm.partials(v)[k] for v in f.y])); end
        line(key, length(vx), vs)
    end
    err(key, e) = (global nerr += 1; global ncase += 1; println(io, key, " ERROR ", first(replace(sprint(showerror, e), '\n' => ' '), 120)))
    for (lab, af) in secs, xh in 0.30:0.05:0.95, d in defls
        for arc in (:xfoil, :inscribed), mg in (0.0, 0.1)
            key = @sprintf("%s xh=%.2f d=%+.1f arc=%s merge=%.1f", lab, xh, d, arc, mg)
            try rec(key, deflect_flap(af, xh, d; arc = arc, merge = mg, close = :intersect)) catch e; err(key, e) end
        end
        for yt in (0.0, 0.1, 0.9, 1.0)
            key = @sprintf("%s xh=%.2f d=%+.1f arc=xfoil yhinge=%.1f", lab, xh, d, yt)
            try rec(key, deflect_flap(af, xh, d; yhinge = yt, close = :intersect)) catch e; err(key, e) end
        end
    end
    for (lab, af) in secs, xh in (0.60, 0.75, 0.90), d in (-30.0, -5.0, -0.5, 0.5, 5.0, 30.0), arc in (:xfoil, :inscribed)
        n = length(af.x); dX = reshape(0.01 .* sin.(pi .* clamp.(af.x, 0, 1)) .^ 2, n, 1); dY = reshape(collect(af.y), n, 1)
        afd = dual_airfoil(af, hcat(dX, zeros(n)), hcat(zeros(n), dY); extra = 1)
        key = @sprintf("DUAL %s xh=%.2f d=%+.1f arc=%s", lab, xh, d, arc)
        try recd(key, deflect_flap(afd, xh, dual_scalar(d, 3, 3); arc = arc, close = :intersect)) catch e; err(key, e) end
    end
    big = load_airfoil(joinpath(PRIV_FF, "validation", "ks_paper_20261114", "flap_rans", "foils", "seed_dense.dat"))
    deflect_flap(big, 0.70, 5.0; close = :intersect)                                  # compiled before timing
    for d in (-30.0, -10.0, -5.0, 5.0, 10.0, 30.0), arc in (:xfoil, :inscribed)
        key = @sprintf("seed_dense(%d nodes) xh=0.70 d=%+.1f arc=%s", length(big.x), d, arc)
        t = @elapsed (f = deflect_flap(big, 0.70, d; arc = arc, close = :intersect))
        tl = @elapsed deflect_flap(big, 0.70, d; arc = arc)
        rec(key, f); @printf("%s: close=:intersect %.3f s (legacy %.4f s)\n", key, t, tl)
    end
end
@printf("%d cases written to %s (%d errors recorded as such)\n", ncase, out, nerr)
