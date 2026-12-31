# The proposed tolerance on the ordering test: the on-surface hinge cases, and identity with the patch elsewhere (outlines written as bits).
using JXfoil, Printf
include(joinpath(@__DIR__, "rev_sections.jl"))
out = ARGS[1]; mode = ARGS[2]
bits(v) = reinterpret(UInt64, Float64.(v))
nerr = 0; n = 0
open(out, "w") do io
    for (lab, af) in rev_sections(), xh in (0.6, 0.7, 0.75, 0.8, 0.9), d in (1.0, 3.0, 5.0, 10.0, 20.0, 30.0), sg in (1, -1), yht in (0.5, 0.1, 0.9, :on)
        dd = sg * d; y = yht === :on ? (dd > 0 ? 0.0 : 1.0) : yht
        for arc in (yht === :on ? (:xfoil,) : (:xfoil, :inscribed))
            global n += 1
            f = try deflect_flap(af, xh, dd; arc = arc, yhinge = y, close = :intersect) catch e; global nerr += 1; write(io, "ERR $lab $xh $dd $y\n"); continue end
            write(io, "$lab $xh $dd $y $arc\n"); write(io, bits(f.x)); write(io, bits(f.y))
        end
    end
end
println("$mode: $n outlines, $nerr errors")
