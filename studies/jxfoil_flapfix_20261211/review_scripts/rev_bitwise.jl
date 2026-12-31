# Reviewer's bitwise check (11 Dec 2026): deflect_flap's default must give the same bits with main's flap.jl and the patched one.
#   julia --project=<pkg> rev_bitwise.jl <out.bin> [new]
# With `new`, an explicit close = :legacy is also compared with the default, in process.
using JXfoil, Printf
include(joinpath(@__DIR__, "rev_sections.jl"))
const FD = JXfoil.ForwardDiff
out = ARGS[1]; isnew = length(ARGS) > 1 && ARGS[2] == "new"
bits(v) = reinterpret(UInt64, Float64.(v))
g = LCG(0xBEEF)
ncase = 0; nerr = 0; nsame = 0; ndiff = 0
call(af, xh, d, kw; legacy = false) = legacy ? deflect_flap(af, xh, d; kw..., close = :legacy) : deflect_flap(af, xh, d; kw...)
function same_outline(f, h)
    length(f.x) == length(h.x) || return false
    vx(a) = [FD.value(v) for v in a]
    all(bits(vx(f.x)) .== bits(vx(h.x))) && all(bits(vx(f.y)) .== bits(vx(h.y))) || return false
    if eltype(f.x) <: FD.Dual
        for k in 1:length(FD.partials(f.x[1]))
            all(bits([FD.partials(v)[k] for v in f.x]) .== bits([FD.partials(v)[k] for v in h.x])) || return false
            all(bits([FD.partials(v)[k] for v in f.y]) .== bits([FD.partials(v)[k] for v in h.y])) || return false
        end
    end
    true
end
open(out, "w") do io
    function rec(key, f)
        global ncase += 1
        vx = [FD.value(v) for v in f.x]; vy = [FD.value(v) for v in f.y]
        write(io, key, '\n'); write(io, Int64(length(vx))); write(io, bits(vx)); write(io, bits(vy))
        if eltype(f.x) <: FD.Dual
            for k in 1:length(FD.partials(f.x[1]))
                write(io, bits([FD.partials(v)[k] for v in f.x])); write(io, bits([FD.partials(v)[k] for v in f.y]))
            end
        end
    end
    function onecase(key, af, xh, d, kw)
        f = try
            call(af, xh, d, kw)
        catch e
            global nerr += 1; write(io, key, " ERROR ", replace(sprint(showerror, e), '\n' => ' '), '\n'); return
        end
        rec(key, f)
        if isnew
            h = call(af, xh, d, kw; legacy = true)
            same_outline(f, h) ? (global nsame += 1) : (global ndiff += 1; println("EXPLICIT :legacy DIFFERS ", key))
        end
    end
    variants = (NamedTuple(), (merge = 0.05,), (merge = 0.2,), (yhinge = 0.25,), (yhinge = 0.8, narc = 5))
    for (lab, af) in rev_sections()
        cases = [(round(unif!(g, 0.35, 0.95); digits = 4), round(unif!(g, -45, 45); digits = 3)) for _ in 1:30]
        append!(cases, [(0.72, d) for d in (-0.7, -0.1, -1e-3, 1e-3, 0.1, 0.7)])
        for (xh, d) in cases, arc in (:xfoil, :inscribed), kw in variants
            arc === :inscribed && haskey(kw, :yhinge) && continue
            onecase(@sprintf("%s xh=%.4f d=%+.3f arc=%s kw=%s", lab, xh, d, arc, string(kw)), af, xh, d, merge(kw, (arc = arc,)))
        end
        # dual outlines: two shape directions (a smooth camber bump, a thickness scale) and the deflection
        n = length(af.x); bump = 0.02 .* sin.(pi .* clamp.(af.x, 0, 1)) .^ 2
        afd = dual_airfoil(af, zeros(n, 2), hcat(bump, collect(af.y)); extra = 1)
        for _ in 1:8, arc in (:xfoil, :inscribed)
            xh = round(unif!(g, 0.45, 0.92); digits = 4); d = round(unif!(g, -40, 40); digits = 3)
            onecase(@sprintf("DUAL %s xh=%.4f d=%+.3f arc=%s", lab, xh, d, arc), afd, xh, dual_scalar(d, 3, 3), (arc = arc,))
        end
    end
end
@printf("%d outlines written, %d errors recorded%s\n", ncase, nerr, isnew ? @sprintf("; explicit :legacy == default in %d, differs in %d", nsame, ndiff) : "")
