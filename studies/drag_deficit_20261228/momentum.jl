# momentum.jl <section> <model> <angle> <jx case>: where the drag is made. From the stored flow field and the wall file: the momentum thickness theta, shape factor H, edge speed Ue and wall friction along each surface;
# the balance of the momentum integral (theta at the tail against friction plus the pressure-gradient term, summed from the nose: equal if the solver keeps momentum); the drag by Squire and Young from the tail and from stations in the wake,
# against the drag summed over the wall; and the same quantities from the panel method at the same lift and the same transition stations (results/layer/jx_*.csv, run with jx_layer.jl).
using Serialization, Printf, TOML
const HERE = @__DIR__; const F = normpath(joinpath(HERE, "..", "..", "TEMP_DELETEABLE", "sweep_fields")); const R = normpath(joinpath(HERE, "..", "stall_test_set_20261227", "results", "runs_m"))
function field(tag)
    d = deserialize(joinpath(F, tag*".jls")); ni, nj = maximum(d.ci), maximum(d.cj); M(v) = (A = fill(NaN, ni, nj); for c in eachindex(v); A[d.ci[c], d.cj[c]] = Float64(v[c]); end; A); (; x=M(d.x), y=M(d.y), u=M(d.u), v=M(d.v), ni, nj, cl=Float64(d.cl), cd=Float64(d.cd), al=Float64(d.alpha)); end
wall(f) = (L = [split(l, ',') for l in Iterators.drop(eachline(f), 1)]; g(k) = [parse(Float64, r[k]) for r in L]; (; x=g(3), y=g(4), ds=g(5), Cp=g(6), Cf=g(7)))
# layer thicknesses on one column: n distance from the wall, q speed along the wall, ue edge speed; the profile is closed at the wall with zero speed and stops where the speed reaches the edge value or its first maximum
function thick(n, q, ue); d = t = 0.; n0 = 0.; r0 = 0.
    for j in eachindex(n); r = q[j]/ue; h = n[j] - n0; d += h*((1 - r0) + (1 - r))/2; t += h*(r0*(1 - r0) + r*(1 - r))/2; n0, r0 = n[j], r; (r >= .9995 || (r > .97 && j < length(n) && q[j+1] <= q[j])) && break; end; (; d, t, edge=n0); end
function surface(d, w)
    nw = length(w.x); i0 = (d.ni - nw)÷2; cols = i0+1:i0+nw; @assert maximum(abs.(d.x[cols, 1] .- w.x)) < 5e-3
    ue = sqrt.(max.(1e-6, 1 .- w.Cp)); s = cumsum(w.ds) .- w.ds./2; ist = argmax(w.Cp); T = NamedTuple[]
    for (k, i) in enumerate(cols)
        a, b = max(1, k-1), min(nw, k+1); tx, ty = w.x[b] - w.x[a], w.y[b] - w.y[a]; h = hypot(tx, ty); tx, ty = tx/h, ty/h; k < ist && ((tx, ty) = (-tx, -ty))
        n = [abs((d.x[i, j] - w.x[k])*(-ty) + (d.y[i, j] - w.y[k])*tx) for j in 1:d.nj]; q = [d.u[i, j]*tx + d.v[i, j]*ty for j in 1:d.nj]; z = thick(n, q, ue[k])
        push!(T, (; side=k < ist ? "lower" : "upper", x=w.x[k], s=abs(s[k] - s[ist]), ue=ue[k], th=z.t, H=z.d/z.t, cf=(k < ist ? -1 : 1)*w.Cf[k], edge=z.edge)); end; T
end
# momentum integral summed from station a to b
function balance(L, x1, x2)
    I = findall(q -> x1 <= q.x <= x2 && q.s > .02, L); f = p = 0.
    for (i, j) in zip(I[1:end-1], I[2:end]); ds = L[j].s - L[i].s; m = (L[i].cf/L[i].ue^2 + L[j].cf/L[j].ue^2)/2; f += m/2*ds; g = ((L[i].H + 2)*L[i].th/L[i].ue + (L[j].H + 2)*L[j].th/L[j].ue)/2; p -= g*(L[j].ue - L[i].ue); end
    (; got=L[I[end]].th - L[I[1]].th, friction=f, gradient=p); end
sy(t, H, u) = 2t*u^((H + 5)/2)
function wake(d, x)            # the whole line across the wake, lower half then upper half; the wake is where the flow turns (|vorticity| above 1 per cent of its largest on the line, the outer edges); the flow through the line carries the loss
    X = Float64[]; Y = Float64[]; U = Float64[]; V = Float64[]; W = Float64[]
    for up in (false, true); I = up ? (d.ni÷2+1:d.ni) : (1:d.ni÷2); K = [i for i in I if d.x[i, 1] > 1.001]; i = K[argmin([abs(d.x[i, 1] - x) for i in K])]; i = clamp(i, 2, d.ni - 1); J = [j for j in 2:d.nj-1 if abs(d.y[i, j]) < .6]; up || (J = reverse(J))
        for j in J; P = ((i-1, j), (i, j-1), (i+1, j), (i, j+1)); G = A = 0.; for k in 1:4; p, q = P[k], P[k%4+1]; ex, ey = d.x[q...] - d.x[p...], d.y[q...] - d.y[p...]; G += (d.u[p...] + d.u[q...])/2*ex + (d.v[p...] + d.v[q...])/2*ey; A += (d.x[p...]*d.y[q...] - d.x[q...]*d.y[p...])/2; end
            push!(X, d.x[i, j]); push!(Y, d.y[i, j]); push!(U, d.u[i, j]); push!(V, d.v[i, j]); push!(W, G/A); end; end
    q = hypot.(U, V); E = findall(>(.01*maximum(abs, W)), abs.(W)); lo, hi = max(1, E[1] - 1), min(length(q), E[end] + 1); m = lo - 1 + argmin(q[lo:hi])
    t = dl = 0.; for k in lo:hi-1; dx, dy = X[k+1] - X[k], Y[k+1] - Y[k]; ue = q[lo] + (q[hi] - q[lo])*(Y[k] + Y[k+1] - 2Y[lo])/2/(Y[hi] - Y[lo]); g(i) = (r = (U[i]*dy - V[i]*dx)/ue; (r*(1 - min(1., q[i]/ue)), r/q[i]*ue*(1 - min(1., q[i]/ue)))); a, b = g(k), g(k+1); t += (a[1] + b[1])/2; dl += (a[2] + b[2])/2; end
    (; t, H=dl/t, ue=(q[lo] + q[hi])/2, y=Y[m], lo=Y[lo], hi=Y[hi], qmin=q[m]); end
function readjx(f); H = readline(f); L = [split(l, ',') for l in Iterators.drop(eachline(f), 2)]; [(; side=String(r[1]), x=parse(Float64, r[3]), s=parse(Float64, r[2]), ue=parse(Float64, r[4]), th=parse(Float64, r[5]), H=parse(Float64, r[6]), cf=parse(Float64, r[7])) for r in L], H; end
function at(L, x, k); I = findall(q -> q.s > .02, L); j = findfirst(i -> L[i].x >= x, I); j === nothing && return getfield(L[I[end]], k); j == 1 && return getfield(L[I[1]], k)
    a = L[I[j-1]]; b = L[I[j]]; getfield(a, k) + (getfield(b, k) - getfield(a, k))*(x - a.x)/(b.x - a.x); end
function friction(L, x1, x2); I = findall(q -> x1 <= q.x <= x2, L); sum(i -> (L[i].cf + L[i+1].cf)/2*abs(L[i+1].x - L[i].x), I[1:end-1]; init=0.); end
function main(sec, model, al, jx; quiet=false)
    tag = @sprintf("%s_%s_%05.2f", sec, model, al); d = field(tag); w = wall(joinpath(R, tag*".toml.surface.csv")); T = surface(d, w); U = filter(q -> q.side == "upper", T); L = reverse(filter(q -> q.side == "lower", T)); d_ = findfirst(f -> occursin("jx_$(jx)_$(@sprintf("%.3f", d.cl))", f) && !occursin("free", f), readdir(joinpath(HERE, "results", "layer")))
    J = d_ === nothing ? nothing : readjx(joinpath(HERE, "results", "layer", readdir(joinpath(HERE, "results", "layer"))[d_])); quiet && return (; d, U, L, J)
    @printf("\n%s   lift %.4f   drag over the wall %.6f\n", tag, d.cl, d.cd); J === nothing || println("   panel method ", J[2])
    for (nm, Q) in (("upper", U), ("lower", L)); P = J === nothing ? nothing : filter(q -> q.side == nm, J[1]); println("  $nm    x     theta x1e4 (flow, panel)    H (flow, panel)      friction x1e3 (flow, panel)    Ue (flow, panel)")
        for x in (.05, .1, .2, .3, .4, .5, .6, .7, .8, .9, .97, .99); f(k, s) = @sprintf("%8.3f %8.3f", s*at(Q, x, k), P === nothing ? NaN : s*at(P, x, k)); @printf("       %5.2f   %s    %s    %s    %s\n", x, f(:th, 1e4), f(:H, 1.), f(:cf, 1e3), f(:ue, 1.)); end
        for (a, b) in ((.05, .97), (.5, .97)); z = balance(Q, a, b); @printf("    momentum balance %.2f to %.2f: theta grows by %.3e; friction %.3e + pressure rise %.3e = %.3e (grown over due: %.3f)\n", a, b, z.got, z.friction, z.gradient, z.friction + z.gradient, z.got/(z.friction + z.gradient)); end
        @printf("    friction drag of the side: flow %.6f", friction(Q, 0., 1.)); P === nothing ? println() : @printf("  panel %.6f\n", friction(P, 0., 1.)); end
    a, b = U[end-3], L[end-3]; @printf("  drag by Squire and Young at the tail: %.6f (upper %.6f lower %.6f)\n", sy(a.th, a.H, a.ue) + sy(b.th, b.H, b.ue), sy(a.th, a.H, a.ue), sy(b.th, b.H, b.ue))
    for x in (1.02, 1.05, 1.1, 1.2, 1.5, 2., 3., 5.); z = wake(d, x); @printf("  wake at x %.2f (y %.3f to %.3f, slowest %.3f at %.3f): theta %.5e  H %.3f  Ue %.4f  drag %.6f\n", x, z.lo, z.hi, z.qmin, z.y, z.t, z.H, z.ue, sy(z.t, z.H, z.ue)); end
end
(abspath(PROGRAM_FILE) == @__FILE__) && main(ARGS[1], ARGS[2], parse(Float64, ARGS[3]), length(ARGS) > 3 ? ARGS[4] : ARGS[1])
