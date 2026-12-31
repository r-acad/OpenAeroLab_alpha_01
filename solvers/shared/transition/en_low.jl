# en_low.jl (30 Dec 2026, third transfer round, item R3; rules in ../../cross_20261230/R3.md): the e^N reading of a wall pressure with the LOW-SPEED SOLVER'S
# laminar march (public solvers/pbcav_s1030/src/pbcav/transition.jl): fine steps that follow the layer's own length, and a layer that separates stays laminar for a short way, in which
# its waves grow on. The rule is READ from that file, not copied: one rule for every solver. en_bl.jl and en_xfoil.jl are untouched and stay the default.
# Incompressible equations: refused above Mach 0.3. ANALYSIS ONLY: where a separation first appears the reading still jumps, so no design gradient may use it (development notes 159.9).
#   en_transition_low(x, y, cp; mach, re, ncrit=9.0, tinf=300.0): wall faces from the lower trailing edge round the nose to the upper one; returns upper, lower (x/c), how_upper, how_lower
module LowSpeedLaminar
    const SOURCE = normpath(joinpath(@__DIR__, "..", "..", "pbcav_s1030", "src", "pbcav", "transition.jl"))
    const NAMES = [:_lam_hs, :_lam_cf, :_lam_di, :LAM_HS, :LAM_PARTS, :LAM_HM, :SEPARATION_ANGLE, :_amplification, :behind_separation, :laminar_end, :_laminar_march]
    name_of(e) = e isa Symbol ? e : !(e isa Expr) ? nothing : e.head === :macrocall ? name_of(e.args[end]) : e.head in (:const, :function, :(=), :call, :where, :(::)) ? name_of(e.args[1]) : nothing
    const FOUND = Set{Symbol}()
    for e in Meta.parseall(read(SOURCE, String)).args
        n = name_of(e); n in NAMES && (Core.eval(@__MODULE__, e); push!(FOUND, n))
    end
    length(FOUND) == length(NAMES) || error("en_low.jl: not in transition.jl any more: ", setdiff(NAMES, FOUND))
end
function en_transition_low(x, y, cp; mach, re, ncrit=9.0, tinf=300.0)
    mach <= 0.3 || error("en_transition_low: the low-speed rule is incompressible; Mach $mach is above 0.3")
    n = length(x); S = zeros(n); for k in 2:n; S[k] = S[k-1] + hypot(x[k] - x[k-1], y[k] - y[k-1]); end
    k0 = clamp(argmax(cp), 2, n - 1); a, b, c = S[k0-1], S[k0], S[k0+1]; p, q, r = cp[k0-1], cp[k0], cp[k0+1]      # the stagnation point as en_transition finds it
    d = (a - b)*(a - c)*(b - c); A = (c*(q - p) + b*(p - r) + a*(r - q))/d; B = (c^2*(p - q) + b^2*(r - p) + a^2*(q - r))/d; s0 = A < 0 ? clamp(-B/2A, a, c) : b
    ue = [_edge(v, mach, tinf)[1] for v in cp]
    function side(I, sign)
        s = vcat(0.0, sign .* (S[I] .- s0)); xs = vcat(x[I[1]], x[I]); e, how, _ = LowSpeedLaminar.laminar_end(s, vcat(0.0, ue[I]), re, ncrit)
        k = clamp(searchsortedlast(s, e), 1, length(s) - 1); xs[k] + (xs[k+1] - xs[k])*(e - s[k])/(s[k+1] - s[k]), how === :amplification ? "N" : how === :limit ? "none" : String(how)
    end
    (xu, hu) = side([k for k in 1:n if S[k] > s0], 1.0); (xl, hl) = side(reverse([k for k in 1:n if S[k] < s0]), -1.0)
    (upper=xu, lower=xl, how_upper=hu, how_lower=hl, sstag=s0)
end
