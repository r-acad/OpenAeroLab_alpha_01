# finest.jl: a quantity along the lower wall, read from the finest cells at each place. Under a patch the cells of the box around it only hold the patch's means, and the friction found there is the wall law's for those means; the run itself stands on the finer cells.
"Whether the patch r = (place of its first cell's edge, cells a chord, values) holds the place x: its two outermost columns at each end are filled from outside and do not count."
covers(r, x) = r[1] + 2/r[2] < x < r[1] + (length(r[3]) - 2)/r[2]
"""
    finest(rows) -> x, v, m

rows: (x0, cells a chord, one value for each column), the box first, then its patches, each finer than the last. Returned in order along the wall: places, values and the cells a chord of each value.
"""
function finest(rows)
    X = Float64[]; V = Float64[]; C = Float64[]
    for (l, r) in enumerate(rows), i in eachindex(r[3])
        x = r[1] + (i - .5)/r[2]; (l == 1 || covers(r, x)) && !any(f -> covers(f, x), rows[l+1:end]) || continue
        push!(X, x); push!(V, r[3][i]); push!(C, r[2])
    end
    o = sortperm(X); X[o], V[o], C[o]
end
"Means over the places within `w` on either side (at least one cell, in whole cells of that place), each value by the width of its cell."
function smoothed(x, v, m, w)
    map(eachindex(x)) do i
        d = (max(1, round(Int, w*m[i])) + .25)/m[i]; a = searchsortedfirst(x, x[i] - d); b = searchsortedlast(x, x[i] + d); sum(v[k]/m[k] for k in a:b)/sum(1/m[k] for k in a:b)
    end
end
