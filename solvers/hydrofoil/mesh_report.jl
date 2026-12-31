# Mesh report of a tunnel mesh of the port: surface spacing along the foil, the nose as a polygon (turning angle per wall
# segment), wall spacing and wall-normal growth, aspect ratios, skewness; with a saved state also y+ of the first cell centre.
#   julia --startup-file=no --threads=4 --project=src mesh_report.jl [state=<tag>] [mesh keys of run_case.jl]
include(joinpath(@__DIR__, "cav_lin.jl"))
kv = Dict{String,String}(split(a, '=')[1] => split(a, '=')[2] for a in ARGS); num(k, d) = parse(Float64, get(kv, k, string(d)))
S = haskey(kv, "state") ? deserialize(joinpath(RESULTS, kv["state"], "state.jls")) : nothing
if S === nothing
    t = time(); G = mesh_from_keys(kv)
    @printf("built in %.0f s; ", time() - t)
else
    G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind)
end
NI, NJ, NIW, NIF = G.NI, G.NJ, G.NIW, G.NIF; X, Y = G.X, G.Y
@printf("%d x %d cells (%d), wake %d per side, foil %d\n", NI, NJ, NI * NJ, NIW, NIF)
# the foil's wall nodes, rotated back to the chord frame (the tunnel is rotated by the incidence about (0.5, 0))
xs = [X[i, 1] for i in NIW+1:NIW+NIF+1]; ys = [Y[i, 1] for i in NIW+1:NIW+NIF+1]
ile = argmin(xs); ds = [hypot(xs[k+1] - xs[k], ys[k+1] - ys[k]) for k in 1:NIF]
@printf("foil cells: lower side %d, upper side %d (leading edge at wall node %d, x %.5f)\n", ile - 1, NIF - ile + 1, ile, xs[ile])
turn = [abs(rad2deg(atan((xs[k] - xs[k-1]) * (ys[k+1] - ys[k]) - (ys[k] - ys[k-1]) * (xs[k+1] - xs[k]), (xs[k] - xs[k-1]) * (xs[k+1] - xs[k]) + (ys[k] - ys[k-1]) * (ys[k+1] - ys[k])))) for k in 2:NIF]
kt = argmax(turn)
@printf("nose polygon: largest turning between neighbouring wall segments %.1f deg (at x/c %.4f); segments turning more than 5 deg: %d, more than 10 deg: %d; cells with x/c < 0.005: lower %d, upper %d\n",
    turn[kt], xs[kt+1], count(>(5), turn), count(>(10), turn), count(k -> xs[k] < 0.005 && k < ile, 1:NIF), count(k -> xs[k+1] < 0.005 && k >= ile, 1:NIF))
rat = [max(ds[k+1] / ds[k], ds[k] / ds[k+1]) for k in 1:NIF-1]; kr = argmax(rat)
@printf("surface interval: smallest %.2e, largest %.2e chord; largest ratio of neighbours %.3f (at x/c %.4f)\n", minimum(ds), maximum(ds), rat[kr], xs[kr+1])
stations = (0.001, 0.003, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 0.99)
at(side, x0) = (ks = side == :upper ? (ile:NIF) : (1:ile-1); k = ks[argmin([abs(0.5 * (xs[k] + xs[k+1]) - x0) for k in ks])]; ds[k])
println("surface interval (chords) at x/c:   ", join([@sprintf("%8.3f", x0) for x0 in stations]))
println("   upper (suction) side:            ", join([@sprintf("%8.5f", at(:upper, x0)) for x0 in stations]))
println("   lower (pressure) side:           ", join([@sprintf("%8.5f", at(:lower, x0)) for x0 in stations]))
# wall-normal: first cell height and growth along the column at mid-chord of the upper side; layers within 0.01 and 0.03 chord
h1 = [G.vol[i, 1] / hypot(G.Sjx[i, 1], G.Sjy[i, 1]) for i in NIW+1:NIW+NIF]
@printf("first cell height on the foil: smallest %.2e, median %.2e, largest %.2e chord; wall aspect ratio (surface interval over height): median %.0f, largest %.0f\n",
    minimum(h1), sort(h1)[end÷2], maximum(h1), sort(ds ./ h1)[end÷2], maximum(ds ./ h1))
for x0 in (0.02, 0.3)
    ks = ile:NIF; k = ks[argmin([abs(0.5 * (xs[k] + xs[k+1]) - x0) for k in ks])]; i = NIW + k
    hj = [G.vol[i, j] / hypot(G.Sjx[i, j], G.Sjy[i, j]) for j in 1:NJ]; dist = cumsum(hj)
    @printf("   upper side, x/c %.2f: growth of the first 20 layers %.3f, largest growth %.3f; layers within 0.003 chord of the wall %d, within 0.01 %d, within 0.03 %d, within 0.1 %d\n",
        x0, (hj[20] / hj[1])^(1 / 19), maximum(hj[j+1] / hj[j] for j in 1:NJ-1), count(<=(0.003), dist), count(<=(0.01), dist), count(<=(0.03), dist), count(<=(0.1), dist))
end
# aspect ratio and skewness of every cell (the midlines of the cell: i direction and j direction)
ar = zeros(NI, NJ); sk = zeros(NI, NJ)
for j in 1:NJ, i in 1:NI
    ax = 0.5 * (X[i+1, j] + X[i+1, j+1] - X[i, j] - X[i, j+1]); ay = 0.5 * (Y[i+1, j] + Y[i+1, j+1] - Y[i, j] - Y[i, j+1])
    bx = 0.5 * (X[i, j+1] + X[i+1, j+1] - X[i, j] - X[i+1, j]); by = 0.5 * (Y[i, j+1] + Y[i+1, j+1] - Y[i, j] - Y[i+1, j])
    la, lb = hypot(ax, ay), hypot(bx, by); ar[i, j] = max(la / lb, lb / la); sk[i, j] = abs(90 - acosd(clamp((ax * bx + ay * by) / (la * lb), -1, 1)))
end
ka = argmax(ar); ks_ = argmax(sk)
@printf("aspect ratio: largest %.0f at cell %s (x %.2f, y %.2f); cells above 500: %d, above 1000: %d\n", ar[ka], string(Tuple(ka)), G.xc[ka], G.yc[ka], count(>(500), ar), count(>(1000), ar))
@printf("skewness (departure of the cell's midlines from a right angle): largest %.1f deg at cell %s (x %.2f, y %.2f); cells above 45 deg: %d, above 60 deg: %d\n", sk[ks_], string(Tuple(ks_)), G.xc[ks_], G.yc[ks_], count(>(45), sk), count(>(60), sk))
if S !== nothing
    P = S.par; q = S.q; yp = Float64[]; xq = Float64[]
    foreach(println, follow_wall_keys!(S)); wf = wall_keys() ? wall_fluxes(Cav(G, P), q) : nothing   # (W1.12 step 2, cav_lin.jl wall_keys) the residual's own wall shear
    for i in NIW+1:NIW+NIF
        sx, sy = G.Sjx[i, 1], G.Sjy[i, 1]; sm = hypot(sx, sy); nx, ny = sx / sm, sy / sm; d1 = 0.5 * G.vol[i, 1] / sm
        ut = abs(-q[2, i, 1] * ny + q[3, i, 1] * nx); push!(yp, d1 * sqrt(P.nu * ut / d1) / P.nu); push!(xq, 0.5 * (xs[i-NIW] + xs[i-NIW+1]))
        if wf !== nothing                                              # (wall keys) u_tau from the tangential part of the residual's friction force and the cell's density
            kf = i - NIW; gxf = wf.fx[kf] + wf.pw[kf] * wf.sx[kf]; gyf = wf.fy[kf] + wf.pw[kf] * wf.sy[kf]; yp[end] = d1 * sqrt(abs(-gxf * ny + gyf * nx) / sm / q[1, i, 1]) / P.nu
        end
    end
    up = (ile:NIF); lo = (1:ile-1)
    @printf("y+ of the first cell centre (from the wall shear of the state): upper side median %.2f, largest %.2f (at x/c %.3f); lower side median %.2f, largest %.2f\n",
        sort(yp[up])[end÷2], maximum(yp[up]), xq[up][argmax(yp[up])], sort(yp[lo])[end÷2], maximum(yp[lo]))
end
