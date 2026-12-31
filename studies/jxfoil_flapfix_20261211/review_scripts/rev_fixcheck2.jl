using JXfoil, Printf
include(joinpath(@__DIR__, "rev_sections.jl"))
out = ARGS[1]
bits(v) = reinterpret(UInt64, Float64.(v))
function xrev(x, xh; w = 0.15)
    ile = argmin(x); n = 0
    for idx in (ile:-1:1, ile:length(x)), k in 2:length(idx)
        a = x[idx[k-1]]; b = x[idx[k]]; (xh - w < a < xh + w || xh - w < b < xh + w) && b <= a && (n += 1)
    end
    n
end
open(out, "w") do io
    for (lab, af) in rev_sections(), xh in (0.6, 0.7, 0.75, 0.8, 0.9), d in (1.0, 3.0, 5.0, 10.0, 20.0, 30.0), sg in (1, -1), yht in (0.5, 0.1, 0.9, :on)
        dd = sg * d; y = yht === :on ? (dd > 0 ? 0.0 : 1.0) : yht
        for arc in (yht === :on ? (:xfoil,) : (:xfoil, :inscribed))
            key = "$lab $xh $dd $y $arc"
            f = try deflect_flap(af, xh, dd; arc = arc, yhinge = y, close = :intersect) catch e; println(io, key, " ERR"); continue end
            extra = ""
            if yht === :on                                   # the hinge must be a node of the closing side, and no fold there
                hx, hy = flap_hinge(af, xh; yhinge = y); ile = argmin(f.x); idx = dd < 0 ? (ile:-1:1) : (ile:length(f.x))
                extra = @sprintf(" hinge-node-dist %.1e xrev-closing %d", minimum(hypot(f.x[i] - hx, f.y[i] - hy) for i in idx), xrev(f.x[idx], xh))
            end
            println(io, key, " ", string(hash((bits(f.x), bits(f.y))), base = 16), extra)
        end
    end
end
