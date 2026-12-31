# F1 of the review (11 Dec 2026): compares two outputs of the reviewer's rev_fixcheck2.jl (one line per outline: key, hash of the
# outline's bits, and for a hinge on the closing surface the distance of the hinge to the nearest closing-side node and the closing
# side's x reversals), before and after the tolerance in the ordering test.
#   julia --startup-file=no f1_compare.jl <before.txt> <after.txt>
parse_line(l) = (t = split(l); onsurf = occursin("hinge-node-dist", l) || (t[end] == "ERR" && parse(Float64, t[4]) in (0.0, 1.0));
                 (key = join(t[1:5], " "), err = t[end] == "ERR", h = t[end] == "ERR" ? "" : t[6], onsurf = onsurf,
                  dh = occursin("hinge-node-dist", l) ? parse(Float64, t[findfirst(==("hinge-node-dist"), t) + 1]) : NaN,
                  xr = occursin("xrev-closing", l) ? parse(Int, t[findfirst(==("xrev-closing"), t) + 1]) : 0))
# an ERR line: the same five key fields (section, hinge, deflection, y/t, arc), then ERR
function load(f)
    d = Dict{String,Any}(); order = String[]
    for l in readlines(f)
        t = split(l)
        if t[end] == "ERR"
            key = join(t[1:5], " ")
            r = (key = key, err = true, h = "", onsurf = parse(Float64, t[4]) in (0.0, 1.0), dh = NaN, xr = 0)
        else
            r = parse_line(l)
        end
        haskey(d, r.key) && error("duplicate key $(r.key) in $f"); d[r.key] = r; push!(order, r.key)
    end
    d, order
end
b, ob = load(ARGS[1]); a, oa = load(ARGS[2])
ob == oa || error("the two files list different cases")
n = length(ob); ons = count(k -> b[k].onsurf, ob)
eb = count(k -> b[k].err, ob); ea = count(k -> a[k].err, oa)
ebo = count(k -> b[k].err && b[k].onsurf, ob)
same = count(k -> !b[k].err && !a[k].err && b[k].h == a[k].h, ob); diff = count(k -> !b[k].err && !a[k].err && b[k].h != a[k].h, ob)
println("outlines: $n ($(ons) with the hinge on the closing surface)")
println("errors: before $eb ($ebo of them hinge on the closing surface), after $ea")
println("outlines without an error in either: identical $same, different $diff")
dh = [a[k].dh for k in oa if a[k].onsurf && !a[k].err]; xr = sum(a[k].xr for k in oa if a[k].onsurf && !a[k].err)
println("after, hinge on the closing surface ($(length(dh)) outlines): largest distance hinge - nearest closing-side node $(maximum(dh)), closing-side x reversals $xr")
newly = [k for k in ob if b[k].err && !a[k].err]
println("cases that threw before and cut after: $(length(newly)); e.g. ", join(newly[1:min(4, end)], "; "))
