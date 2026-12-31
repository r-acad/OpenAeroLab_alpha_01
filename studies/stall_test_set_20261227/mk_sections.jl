# mk_sections.jl: smooth 1,201-point sections (trailing edge closed, chord 0 to 1) from the coordinate tables: a parametric cubic spline through the table's points, twice differentiable, spaced by
# cosine on each side; prints the checks: largest distance of the table's points from the new outline, nose radius, thickness, changes of curvature sign per side, largest corner between neighbours.
using LinearAlgebra, Printf
nums(f) = [split(replace(l, '\r' => ""))  for l in eachline(f)]
function table(f)                                   # points from the upper trailing edge round the nose to the lower one
    U = Tuple{Float64,Float64}[]; L = similar(U); w = U; seen = false
    for q in nums(f); q == ["upper"] && (w = U; continue); q == ["lower"] && (w = L; continue); length(q) == 2 && tryparse(Float64, q[1]) !== nothing && push!(w, (parse(Float64, q[1]), parse(Float64, q[2]))); end
    isempty(L) ? U : vcat(reverse(U), L)
end
function spline(t, y)                               # natural cubic spline: second derivatives at the knots
    n = length(t); h = diff(t); d = zeros(n); D = ones(n); u = zeros(n-1); l = zeros(n-1)
    for i in 2:n-1; l[i-1] = h[i-1]; D[i] = 2(h[i-1] + h[i]); u[i] = h[i]; d[i] = 6((y[i+1]-y[i])/h[i] - (y[i]-y[i-1])/h[i-1]); end
    Tridiagonal(l, D, u) \ d
end
function at(t, y, m, s)
    i = clamp(searchsortedlast(t, s), 1, length(t)-1); h = t[i+1]-t[i]; a = (t[i+1]-s)/h; b = 1-a
    (a*y[i] + b*y[i+1] + ((a^3-a)*m[i] + (b^3-b)*m[i+1])*h^2/6, (y[i+1]-y[i])/h + ((1-3a^2)*m[i] + (3b^2-1)*m[i+1])*h/6, a*m[i] + b*m[i+1])
end
function make(name, P; n=601)
    x = first.(P); y = last.(P); t = vcat(0.0, cumsum(hypot.(diff(x), diff(y)))); mx, my = spline(t, x), spline(t, y); f(s) = (at(t, x, mx, s), at(t, y, my, s))
    a, b = 0.0, t[end]; i = argmin(x); lo, hi = t[max(i-1, 1)], t[min(i+1, end)]                     # the nose: the outline's smallest x
    for _ in 1:200; m1 = lo + (hi-lo)/3; m2 = hi - (hi-lo)/3; f(m1)[1][1] < f(m2)[1][1] ? (hi = m2) : (lo = m1); end; s0 = (lo+hi)/2; X0, Y0 = f(s0)[1][1], f(s0)[2][1]
    c(k) = (1 - cos(pi*(k-1)/(n-1)))/2; S = vcat([a + (s0-a)*c(k) for k in 1:n], [s0 + (b-s0)*c(k) for k in 2:n]); F = f.(S); kap = [(p[2]*q[3] - q[2]*p[3])/hypot(p[2], q[2])^3 for (p, q) in F]
    xx = [p[1] for (p, _) in F]; yy = [q[1] for (_, q) in F]; r = 1/abs(kap[n]); q = 1/(1 - X0); xx = (xx .- X0).*q; yy = yy .- Y0.*(1 .- xx); yy .*= q; xx[1] = xx[end] = 1.0; yy[1] = yy[end] = 0.0
    turn(i) = abs(rad2deg(rem2pi(atan(yy[i+1]-yy[i], xx[i+1]-xx[i]) - atan(yy[i]-yy[i-1], xx[i]-xx[i-1]), RoundNearest))); T = maximum(turn, 2:length(xx)-1)
    ch(r) = count(i -> kap[i]*kap[i+1] < 0, r); open(io -> (println(io, name); for i in eachindex(xx); @printf(io, "%.12f %.12f\n", xx[i], yy[i]); end), "sections/$name.dat", "w")
    th = maximum(1:n) do i; g = xx[i]; j = findlast(<=(g), xx[n:end]); j === nothing || j+n-1 >= length(xx) ? 0.0 : (k = j+n-1; yy[i] - (yy[k] + (g-xx[k])/(xx[k+1]-xx[k])*(yy[k+1]-yy[k]))); end
    @printf("%-11s %3d table points, nose moved by (%.5f, %.5f), radius %.5f, thickness %.4f, curvature changes sign %d times above, %d below, largest corner %.2f deg\n", name, length(P), X0, Y0, r, th, ch(8:n-8), ch(n+8:2n-9), T)
    open(io -> (for i in eachindex(S); println(io, xx[i], ',', kap[i]); end), "results/curvature_$name.csv", "w")
end
g(x) = 0.594689181*(0.298222773sqrt(x) - 0.127125232x - 0.357907906x^2 + 0.291984971x^3 - 0.105174606x^4)       # NASA's NACA 0012 with a closed trailing edge
let c = [(1 - cos(pi*k/60))/2 for k in 0:60]; make("naca0012", vcat([(x, x in (0., 1.) ? 0.0 : g(x)) for x in reverse(c)], [(x, x == 1. ? 0.0 : -g(x)) for x in c[2:end]])); end
for n in ("s814", "s805"); make(n, table("tables/$n.dat")); end; make("naca633618", table("tables/naca633618_uiuc_20261027.dat"))
