# D-1 fix study (11 Dec 2026): the default construction must be bitwise unchanged. Run once with the main checkout's JXfoil and once
# with the worktree's; each run writes every case's outline as raw bits (x, y; for dual outlines also every partial), and
# bitwise_compare.jl compares the two files exactly. With the worktree's JXfoil (argument `new`) the run also checks, in process,
# that an explicit close = :legacy gives the same bits as the keyword left out.
#   julia --startup-file=no --threads=1 --project=<JXfoil> bitwise_default.jl <out.bin> [new]
# Cases: 7 sections (the battery's three files, NACA 0012/2412/4412/0018 from naca4_airfoil) x hinges 0.60..0.85 (step 0.05) x
# deflections -30..30 (step 1, without 0) and +-0.5, +-2.5, +-7.3 x both arcs x merge 0 and 0.1; the battery's y/t 0.3 and 0.7;
# dual outlines (two shape directions and the deflection) on a subset.
using JXfoil, Printf
include(joinpath(@__DIR__, "common.jl"))
out = ARGS[1]; isnew = length(ARGS) > 1 && ARGS[2] == "new"
FDm = JXfoil.ForwardDiff
secs = sections()
hinges = 0.60:0.05:0.85
defls = vcat(collect(-30.0:1.0:-1.0), collect(1.0:1.0:30.0), [-7.3, -2.5, -0.5, 0.5, 2.5, 7.3])
bits(v) = reinterpret(UInt64, Float64.(v))
ncase = 0; nsame = 0; nfail = 0
open(out, "w") do io
    function rec(key, f)
        global ncase += 1
        write(io, key, '\n'); write(io, Int64(length(f.x))); write(io, bits(f.x)); write(io, bits(f.y))
    end
    function recd(key, f)                                    # a dual outline: values, then each direction's partials
        global ncase += 1
        vx = [FDm.value(v) for v in f.x]; vy = [FDm.value(v) for v in f.y]
        write(io, key, '\n'); write(io, Int64(length(vx))); write(io, bits(vx)); write(io, bits(vy))
        for k in 1:length(FDm.partials(f.x[1]))
            write(io, bits([FDm.partials(v)[k] for v in f.x])); write(io, bits([FDm.partials(v)[k] for v in f.y]))
        end
    end
    for (lab, af) in secs, xh in hinges, d in defls, arc in (:xfoil, :inscribed), mg in (0.0, 0.1)
        key = @sprintf("%s xh=%.2f d=%+.1f arc=%s merge=%.1f", lab, xh, d, arc, mg)
        f = try
            mg > 0 ? deflect_flap(af, xh, d; arc = arc, merge = mg) : deflect_flap(af, xh, d; arc = arc)
        catch e
            global nfail += 1; write(io, key, " ERROR ", replace(sprint(showerror, e), '\n' => ' '), '\n'); continue
        end
        rec(key, f)
        if isnew                                             # the explicit default equals the keyword left out, bit for bit
            g = mg > 0 ? deflect_flap(af, xh, d; arc = arc, merge = mg, close = :legacy) : deflect_flap(af, xh, d; arc = arc, close = :legacy)
            (g.x == f.x && g.y == f.y && all(bits(g.x) .== bits(f.x)) && all(bits(g.y) .== bits(f.y))) ? (global nsame += 1) :
                println("EXPLICIT close=:legacy DIFFERS: ", key)
        end
    end
    for lab in ("n652415",), yt in (0.3, 0.7), d in (5.0, -5.0, 10.0)   # the battery's hinge-height cases (and their mirror)
        af = Dict(secs)[lab]; rec(@sprintf("%s xh=0.75 d=%+.1f arc=xfoil yhinge=%.1f", lab, d, yt), deflect_flap(af, 0.75, d; yhinge = yt))
    end
    for (lab, af) in secs, xh in (0.70, 0.75), d in (-30.0, -10.0, -5.0, 5.0, 10.0, 30.0), arc in (:xfoil, :inscribed)
        n = length(af.x); dX = reshape(0.01 .* sin.(pi .* clamp.(af.x, 0, 1)) .^ 2, n, 1); dY = reshape(collect(af.y), n, 1)
        afd = dual_airfoil(af, hcat(dX, zeros(n)), hcat(zeros(n), dY); extra = 1)
        key = @sprintf("DUAL %s xh=%.2f d=%+.1f arc=%s", lab, xh, d, arc)
        try
            recd(key, deflect_flap(afd, xh, dual_scalar(d, 3, 3); arc = arc))
        catch e
            global nfail += 1; write(io, key, " ERROR ", replace(sprint(showerror, e), '\n' => ' '), '\n')
        end
    end
end
@printf("%d cases written to %s (%d construction errors recorded as such)%s\n", ncase, out, nfail,
        isnew ? @sprintf("; explicit close=:legacy identical to the default in %d cases", nsame) : "")
