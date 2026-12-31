# Stage 20 (development notes section 58, A-3): adjoint shape sensitivities of C_L and C_D along the airfoil surface.
#   <flux env> julia --startup-file=no --threads=8 --project=src shape_run.jl <state tag> [key=value ...]
# Needs work/<tag>_adjoint.jls (adjoint_run.jl). Writes work/<out>_shape.jls and prints the noise measure.
# keys: eps (node displacement, 1e-7 chord), decay (distance over which the displacement fades into the mesh, 0.5 chord),
#       period (surface nodes perturbed together are this many nodes apart, 8), check (number of nodes also done alone, 3),
#       out (state tag)
# Design variable: the displacement d_m of surface node m along the outward surface normal. Every node of its mesh line
# moves with it, by d_m n_m w(s), w falling smoothly from 1 at the wall to 0 at the distance `decay` along the line, so
# that the boundary-layer cells move rigidly. The trailing-edge node is not moved (it would move the wake cut).
#   dC/dd_m = (partial C / partial d_m) - lambda . (partial G / partial d_m),
# both partial derivatives at fixed unknowns, by central differences between two displaced meshes.
# Nodes `period` apart are displaced together: a node changes the metrics of the two cell columns beside its mesh line,
# hence the equations of the columns within the stencil radius of those, and the loads of its two wall faces; with
# period 8 these sets do not overlap. `check` nodes are also displaced alone, with the product taken over the whole field.
# Reported: g_m = dC/dd_m / ds_m, the sensitivity per unit surface length (ds_m: the surface length belonging to node m).
include(joinpath(@__DIR__, "exact_lin.jl"))
tag = ARGS[1]; kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
num(k, d) = parse(Float64, get(kv, k, string(d)))
eps = num("eps", 1e-7); decay = num("decay", 0.5); P = Int(num("period", 8)); ncheck = Int(num("check", 3)); out = get(kv, "out", tag)
ad = deserialize(joinpath(@__DIR__, "work", tag * "_adjoint.jls"))
L = load_job(joinpath(CAMPAIGN, ad.dir); level=ad.level, vortex=isodd(length(ad.x))); s = L.s
x = copy(ad.x); N = nunk(L); setq!(L, x); nd = L.nodes; NI, NJ, NIW, NIF = s.NI, s.NJ, s.NIW, s.NIF
uinf = hypot(Float64(s.uxi), Float64(s.uyi))
@printf("%s: %s level 1/%d; flux %s floor %s; eps %.1e, decay %.2f c, period %d\n", tag, ad.dir, ad.level,
    get(ENV, "LUDWIG_KINETIC_FLUX", "default"), get(ENV, "LUDWIG_KINETIC_SHEAR_FLOOR", "-"), eps, decay, P)
# surface nodes: i = NIW+1 ... NIW+NIF+1 at j = 1; the first and the last are the trailing edge
nodes = collect(NIW+2:NIW+NIF)
X0, Y0 = nd.X, nd.Y
"Outward unit normal at surface node i, and the weights w(j) along its mesh line."
function node_geometry(i)
    tx = X0[i+1, 1] - X0[i-1, 1]; ty = Y0[i+1, 1] - Y0[i-1, 1]; nx, ny = ty, -tx; nn = hypot(nx, ny); nx /= nn; ny /= nn
    (nx * (X0[i, 2] - X0[i, 1]) + ny * (Y0[i, 2] - Y0[i, 1])) < 0 && ((nx, ny) = (-nx, -ny))
    w = zeros(NJ + 1); sdist = 0.0
    for j in 1:NJ+1
        j > 1 && (sdist += hypot(X0[i, j] - X0[i, j-1], Y0[i, j] - Y0[i, j-1]))
        t = min(sdist / decay, 1.0); w[j] = 1 - 3t^2 + 2t^3
    end
    nx, ny, w
end
geo = Dict(i => node_geometry(i) for i in nodes)
ds = Dict(i => 0.5 * (hypot(X0[i+1, 1] - X0[i, 1], Y0[i+1, 1] - Y0[i, 1]) + hypot(X0[i, 1] - X0[i-1, 1], Y0[i, 1] - Y0[i-1, 1])) for i in nodes)
function displaced(list, e)
    X = copy(X0); Y = copy(Y0)
    for i in list
        nx, ny, w = geo[i]
        for j in 1:NJ+1; X[i, j] += e * nx * w[j]; Y[i, j] += e * ny * w[j]; end
    end
    (X=X, Y=Y, NIW=nd.NIW, NIF=nd.NIF, NI=nd.NI, NJ=nd.NJ)
end
"Residual and per-face loads at the fixed unknowns on a displaced mesh."
function evaluate(list, e)
    Lp = lin_on_nodes(L, displaced(list, e)); R = residual(Lp, x); cl, cd = face_loads(Lp)
    R, cl, cd
end
lamL, lamD = ad.lamL, ad.lamD
gL = Dict{Int,Float64}(); gD = Dict{Int,Float64}(); t0 = time()
cellrange(i) = max(1, i - 4):min(NI, i + 3)                      # cell columns whose equations node i can change
function window_dot(lam, dG, i)
    acc = 0.0
    for j in 1:NJ, ii in cellrange(i), v in 1:NV
        k = v + NV * ((ii - 1) + NI * (j - 1)); acc += lam[k] * dG[k]
    end
    acc
end
for c in 0:P-1
    list = [i for i in nodes if (i - NIW - 2) % P == c]
    Rp, clp, cdp = evaluate(list, eps); Rm, clm, cdm = evaluate(list, -eps)
    dG = (Rp .- Rm) ./ (2eps); dcl = (clp .- clm) ./ (2eps); dcd = (cdp .- cdm) ./ (2eps)
    for i in list
        f = i - NIW                                              # wall faces f-1 and f (faces 1..NIF) touch node i
        pL = sum(dcl[max(1, f - 1):min(NIF, f)]); pD = sum(dcd[max(1, f - 1):min(NIF, f)])
        vort = L.vortex ? -0.5 * uinf * pL : 0.0                 # the vortex equation's own dependence on the geometry
        gL[i] = pL - window_dot(lamL, dG, i) - (L.vortex ? lamL[N] * vort : 0.0)
        gD[i] = pD - window_dot(lamD, dG, i) - (L.vortex ? lamD[N] * vort : 0.0)
    end
    @printf("  colour %d/%d: %d nodes, %.0f s\n", c + 1, P, length(list), time() - t0); flush(stdout)
end
# check: a few nodes displaced alone, the product over the whole field
picks = nodes[round.(Int, range(length(nodes) * 0.2, length(nodes) * 0.8; length=ncheck))]
for i in picks
    Rp, clp, cdp = evaluate([i], eps); Rm, clm, cdm = evaluate([i], -eps)
    dG = (Rp .- Rm) ./ (2eps); pL = sum(clp .- clm) / (2eps); pD = sum(cdp .- cdm) / (2eps)
    # the vortex row of dG already holds its geometric dependence
    fL = pL - dot(lamL, dG); fD = pD - dot(lamD, dG)
    @printf("check node %d (x/c %.3f): whole field dCL %.8e dCD %.8e | windowed %.8e %.8e | relative difference %.1e %.1e\n", i, X0[i, 1], fL, fD,
        gL[i], gD[i], abs(fL - gL[i]) / max(abs(fL), 1e-300), abs(fD - gD[i]) / max(abs(fD), 1e-300))
end
xs = [X0[i, 1] for i in nodes]; ys = [Y0[i, 1] for i in nodes]
sL = [gL[i] / ds[i] for i in nodes]; sD = [gD[i] / ds[i] for i in nodes]
ile = argmin(xs)
"Noise measure: rms of the second difference over the rms of the signal, on one surface, over x/c in (0.05, 0.95)."
function noise(v, idx)
    k = [n for n in idx[2:end-1] if 0.05 < xs[n] < 0.95]
    d2 = [v[n-1] - 2v[n] + v[n+1] for n in k]
    sqrt(sum(abs2, d2) / length(d2)) / sqrt(sum(abs2, v[k]) / length(k))
end
lower = 1:ile; upper = ile:length(nodes)
@printf("NOISE %s: dCD/dn lower %.4e upper %.4e | dCL/dn lower %.4e upper %.4e   (rms second difference / rms signal, 0.05 < x/c < 0.95)\n", tag,
    noise(sD, lower), noise(sD, upper), noise(sL, lower), noise(sL, upper))
@printf("sums: dCL = %.6e, dCD = %.6e for a unit outward displacement of every node\n", sum(values(gL)), sum(values(gD)))
serialize(joinpath(@__DIR__, "work", out * "_shape.jls"), (; tag, dir=ad.dir, level=ad.level, nodes, x=xs, y=ys, ds=[ds[i] for i in nodes],
    gL=[gL[i] for i in nodes], gD=[gD[i] for i in nodes], sL, sD, eps, decay, period=P,
    noise=(; dD_lower=noise(sD, lower), dD_upper=noise(sD, upper), dL_lower=noise(sL, lower), dL_upper=noise(sL, upper))))
println("END shape ", tag)
