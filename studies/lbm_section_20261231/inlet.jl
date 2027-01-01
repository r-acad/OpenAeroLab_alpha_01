# inlet.jl: the surrounding RANS flow where the box could begin (upper surface): edge speed, layer thickness, momentum thickness, friction speed, speed across the stream, pressure; and the two walls of results/lines.csv. Prints only.
include("field.jl"); using Printf
L = [split(l, ',') for l in Iterators.drop(eachline("results/lines.csv"), 1)]; wall(n) = [(parse(Float64, a[2]), parse(Float64, a[3])) for a in L if a[1] == n]; tail, top = wall("tail"), wall("top")
at1(P, x) = (k = clamp(searchsortedlast(first.(P), x), 1, length(P) - 1); a = P[k]; b = P[k+1]; a[2] + (b[2] - a[2])*(x - a[1])/(b[1] - a[1]))
S = [(F0.X[1, i], F0.Y[1, i]) for i in 1:577 if F0.X[1, i] <= 1.0005]; i0 = argmin(first.(S))
surf = S[1:i0][end÷2][2] > S[i0:end][end÷2][2] ? sort(S[1:i0]) : sort(S[i0:end])
println("tail line ", tail[1], " to ", tail[end], "; top line ", top[1], " to ", top[end])
for x in (.40, .45, .50, .55, .60, .6753)
    y0 = at1(surf, x); d = 10 .^ range(-5, log10(.35), length=400); q = [at(x, y0 + a, :u, :v, :cp, :k) for a in d]; u = getindex.(q, 1); sp = [hypot(a[1], a[2]) for a in q]
    tot = [a[3] + hypot(a[1], a[2])^2 for a in q]; ie = findfirst(>=(.99), tot); ue = u[ie]; th = sum((u[k]/ue*(1 - u[k]/ue) + u[k+1]/ue*(1 - u[k+1]/ue))/2*(d[k+1] - d[k]) for k in 1:ie-1); ds = sum((2 - (u[k] + u[k+1])/ue)/2*(d[k+1] - d[k]) for k in 1:ie-1)
    ut = sqrt(u[1]/d[1]/1.52e6); @printf("x %.4f surface y %.4f slope %+.3f: layer %.4f, edge speed %.3f, displacement %.5f, momentum %.5f, shape %.2f, friction speed/edge %.4f, Cp at the wall %.3f, at 0.35 above %.3f; v at the edge %+.3f, at 0.35 %+.3f; u at 0.35 %.3f; largest k %.4f\n", x, y0, (at1(surf, x + .005) - at1(surf, x - .005))/.01, d[ie], ue, ds, th, ds/th, ut/ue, q[1][3], q[end][3], q[ie][2], q[end][2], q[end][1], maximum(last.(q)))
end
for x in (1.05, 1.2, 1.4, 1.63); y0 = at1(tail, x); y1 = at1(top, x); q = [at(x, y0 + t*(y1 - y0), :u, :v, :cp) for t in (0, .1, .25, .5, .75, 1)]; @printf("x %.2f walls %.4f %.4f: u %s, Cp %s\n", x, y0, y1, join([@sprintf("%.2f", a[1]) for a in q], " "), join([@sprintf("%.3f", a[3]) for a in q], " ")); end
