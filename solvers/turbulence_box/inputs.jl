# inputs.jl: reads the key=value words of hump.jl and channel.jl and refuses what these programs would not understand, instead of changing or ignoring it.
const CSGS = Dict("wale" => "0.5", "vreman" => "0.07", "none" => "0")      # the usual constants of the eddy models
runname(args) = isempty(args) || occursin('=', args[1]) ? error("the first word is the name of the run, then key=value words") : args[1]
"""
    inputs!(K, args; words, switches, whole, texts, own)

Puts the key=value words of `args` into the defaults `K`. own(K) fills in values that depend on others, after reading. Then every value must fit its key: one of `words[key]`; 0 or 1 for the keys in `switches`; a whole number for those in `whole`; anything for those in `texts`; a number for all others.
"""
function inputs!(K, args; words=Dict{String,Tuple}(), switches=(), whole=(), texts=(), own=identity)
    for a in args
        occursin('=', a) || error("`$a` is not of the form key=value"); k, v = split(a, "="; limit=2)
        haskey(K, k) || error("unknown key $k; known are " * join(sort!(collect(keys(K))), ", ")); K[k] = v
    end
    for (k, w) in words; K[k] in w || error("$k=$(K[k]) is unknown: " * join(w, ", ", " or ")); end
    own(K)
    for (k, v) in K
        (k in texts || haskey(words, k)) && continue
        k in switches && (v in ("0", "1") || error("$k=$v: this is a switch, 0 or 1"); continue)
        k in whole && (tryparse(Int, v) === nothing && error("$k=$v: a whole number is needed"); continue)
        x = tryparse(Float64, v); x !== nothing && isfinite(x) || error("$k=$v: a number is needed")
    end
    K
end
"Three numbers from, to and height, from `x1:x2:z`."
function triple(q, k)
    a = tryparse.(Float64, split(q, ':')); length(a) == 3 && !any(isnothing, a) && a[1] < a[2] && a[3] > 0 || error("$k=$q: three numbers are needed, from:to:height")
    Float64.(a)
end
