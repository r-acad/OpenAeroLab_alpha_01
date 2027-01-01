# field.jl: the stored RANS flow (flow_fields.vtu of Airfoil Lab, C mesh, 576 x 128 cells) as functions of place, in the section's own axes (chord 1 along x, stream at 13.87 degrees), speeds over the far stream
const RD = joinpath(@__DIR__, "reference", "rans_plain")
function vtu(f)
    s = read(f, String); part(a) = (i = last(findnext(a, s, 1)); j = first(findnext("</DataArray>", s, i)); parse.(Float64, split(SubString(s, nextind(s, i), prevind(s, j))))); q = part("<Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">")
    X = reshape(q[1:3:end], 129, 577); Y = reshape(q[2:3:end], 129, 577); g(n) = (m = match(Regex("<DataArray[^>]*Name=\"$n\"[^>]*>"), s); i = m.offset + length(m.match); j = first(findnext("</DataArray>", s, i)); reshape(parse.(Float64, split(SubString(s, i, prevind(s, j)))), 128, 576))
    m4(A) = [(A[j, i] + A[j+1, i] + A[j, i+1] + A[j+1, i+1])/4 for j in 1:128, i in 1:576]; (; X, Y, x=m4(X), y=m4(Y), u=g("velocity_u"), v=g("velocity_v"), cp=g("Cp"), k=g("k"), om=g("omega"))
end
const F0 = vtu(joinpath(RD, "flow_fields.vtu"))
"Value of the fields named at (x, y): bilinear between the four cell centres around the place; nearest quadrilateral searched from the nearest centre."
function at(x, y, names...; F=F0)
    k = argmin([(F.x[c] - x)^2 + (F.y[c] - y)^2 for c in eachindex(F.x)]); j0, i0 = Tuple(CartesianIndices(F.x)[k]); best = (Inf, 1, 1, 0., 0.)
    for i in max(1, i0-2):min(575, i0+1), j in max(1, j0-2):min(127, j0+1)
        a, b, c, e = ((F.x[j, i], F.y[j, i]), (F.x[j, i+1], F.y[j, i+1]), (F.x[j+1, i], F.y[j+1, i]), (F.x[j+1, i+1], F.y[j+1, i+1])); s = t = .5
        for _ in 1:20; p = (1-s)*(1-t) .* a .+ s*(1-t) .* b .+ (1-s)*t .* c .+ s*t .* e .- (x, y); xs, ys = (1-t) .* (b .- a) .+ t .* (e .- c); xt, yt = (1-s) .* (c .- a) .+ s .* (e .- b); D = xs*yt - xt*ys; abs(D) < 1e-30 && break; s -= (p[1]*yt - p[2]*xt)/D; t -= (xs*p[2] - ys*p[1])/D; abs(s) + abs(t) > 1e3 && break; end
        o = max(-s, s - 1, -t, t - 1, 0.); (isnan(o) || o >= best[1]) || (best = (o, i, j, s, t)); end
    (o, i, j, s, t) = best; s = clamp(s, 0, 1); t = clamp(t, 0, 1); map(n -> (A = getfield(F, n); (1-s)*(1-t)*A[j, i] + s*(1-t)*A[j, i+1] + (1-s)*t*A[j+1, i] + s*t*A[j+1, i+1]), names)
end
"Streamline from (x, y), forward (dir 1) or back (-1), until x leaves [a, b]."
function line(x, y, a, b; dir=1, h=.002); P = [(x, y)]; while a <= x <= b && length(P) < 5000; u, v = at(x, y, :u, :v); q = hypot(u, v); u2, v2 = at(x + dir*h/2*u/q, y + dir*h/2*v/q, :u, :v); q = hypot(u2, v2); x += dir*h*u2/q; y += dir*h*v2/q; push!(P, (x, y)); end; P; end
