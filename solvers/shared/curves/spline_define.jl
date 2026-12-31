# THE ONE AIRFOIL PARAMETRISATION (user, 11 Dec 2026: "We need to have exactly the same geometry parameterization in all the solvers. Use
# the best for all ... Remesh on the pure spline ... Don't cut corners, go for a world class solution everywhere").
# Writes the definition every solver reads: a two-level B-spline (spline_multilevel.jl): the BASE, one clamped B-spline of degree 4 holding
# the section to `tol` (default 1e-5 chord, against the section's own exact points) and FAIRED within it, and the DESIGN knots of the transonic optimiser's final
# form (sp_ncp 15, sp_ratio 3, sp_dropup 1: 14 control points, 12 design variables), embedded exactly in the base's knots.
# Sources, best first: an exact generator at full precision (naca66mod:<tau>:<f>[:sharp], naca4:<code>), else a coordinate file (.dat)
# (resampled through a cubic: its nose is only as good as its stations), else the spline of an iteration file (.jls).
# Outputs: <out>.jls (definition: spline=(p,U,P) the base, design=(Uc, free), fit record, provenance), <out>.json (the same curve and design
# level as the canonical exchange record, Airfoil Lab's schema org.ludwig.airfoil-nurbs with a "design" block, written by
# CMeshGen.write_airfoil_spline_json and read back exactly; 11 Dec 2026, one-geometry stage S2) and <out>.dat (dense sample of the base,
# lower trailing edge -> nose -> upper trailing edge, for tools that take points; the solvers mesh the definition itself, on the curve).
#   julia --startup-file=no --project=src spline_define.jl <source> <out stem> [tol=1e-5] [nsrc=4000] [m=6000] [check=1] [nfoil=256]
#         [fair=1] [energy=mvc|e3] [anchor=1e-6] [refine=0.5] [outer=600] [spline_degree=4 sp_ncp=15 sp_ratio=3 sp_dropup=1]
#         [tolle=1e-7 lephi=6 lepts=25] (the lofted nose's leading-edge circle points)
# fair=1 (default): the base is the fairest curve within the tolerances (fit_faired: knots by position to refine*tol, then the least
# variation of curvature int (d kappa/ds)^2 ds (energy=mvc, the default since 11 Dec 2026; e3: the parametric third-derivative energy) with
# every constraint point within its band, trust-region quadratic programmes); fair=0: the position fit alone.
# Source naca66mod:<tau>:<f>:<sharp|blunt>:<perpendicular|naca|lofted>:<spline|fair> (see source_points); the AC75 definition is
# naca66mod:0.10:0.020:sharp:lofted:fair.
using Printf, Serialization, LinearAlgebra
include(joinpath(@__DIR__, "spline_core.jl")); include(joinpath(@__DIR__, "spline_multilevel.jl"))
const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const TOOLS = @__DIR__
isdefined(Main, :CMeshGen) || include(joinpath(REPO, "src", "cmesh", "cmesh_gen.jl"))
isdefined(Main, :NACA66Mod) || include(joinpath(TOOLS, "naca66mod_section.jl"))      # the NACA 66(mod) generator (module only)
length(ARGS) >= 2 || error("usage: spline_define.jl <source> <out stem> [keys]")
src, out = ARGS[1], ARGS[2]; kv = Dict(split(a, "=")[1] => split(a, "=")[2] for a in ARGS[3:end] if occursin("=", a))
const COMMAND = "spline_define.jl " * join(ARGS, " ")
println("command: julia ", COMMAND, "  (BLAS threads ", BLAS.get_num_threads(), ", Julia threads ", Threads.nthreads(), ")")
num(k, d) = haskey(kv, k) ? parse(Float64, kv[k]) : d
p = Int(num("spline_degree", 4)); ncpk = Int(num("sp_ncp", 15)); ratio = num("sp_ratio", 3.0); dropup = Int(num("sp_dropup", 1))
m = Int(num("m", 6000)); tol = num("tol", 1e-5); nsrc = Int(num("nsrc", 4000)); fair = num("fair", 1) > 0; refine = num("refine", 0.5)
energy = Symbol(get(kv, "energy", "mvc")); anchor = num("anchor", 1e-6); outer = Int(num("outer", 600))   # (outer: the fairing's pass cap, fit_faired's default)
tolle = num("tolle", 1e-7); lephi = num("lephi", 6.0); lepts = Int(num("lepts", 25))   # the lofted nose's leading-edge circle points
"""The section's points (lower trailing edge -> nose -> upper trailing edge) as a named tuple: x, y (the fill: they seed the knots),
xc, yc, tolc (the constraints of the faired fit: every point within its tolerance), groups (contiguous index ranges of the constraint
points, each one smooth piece: the curvature report's three-point circles never span two pieces; 11 Dec 2026, review finding 8), exact, what."""
function source_points(src)
    if startswith(src, "naca66mod:")
        w = split(src, ':'); tau = parse(Float64, w[2]); f = parse(Float64, w[3]); te = length(w) > 3 ? Symbol(w[4]) : :sharp
        nz = length(w) > 4 ? Symbol(w[5]) : :perpendicular; th = length(w) > 5 ? Symbol(w[6]) : :spline
        # nose: perpendicular (the generator's default: offsets perpendicular to the a-series line up to the tip), naca (the NACA radius
        # convention through a camber polynomial below x 0.005), or lofted (NACA Report 824 practice: the ordinates where the report
        # defines them, x >= 0.005, the leading-edge circle at the tip, and the fairest curve between; the naca nose only seeds the knots).
        # thickness: spline (the interpolating cubic in theta) or fair (NACA66Mod.thickness_fair: within the table's printed precision).
        xu, yu, xl, yl, info = NACA66Mod.section(tau, f; N=nsrc, te, nose=(nz === :lofted ? :naca : nz), thickness=th)
        x = vcat(reverse(xl), xu[2:end]); y = vcat(reverse(yl), yu[2:end])
        what = @sprintf("NACA 66(mod) generator tools/naca66mod_section.jl, tau %.3f, f %.3f, %s, nose %s, thickness %s, %d cosine stations per surface at full precision (rho_LE %.6f)", tau, f, te, nz, th, nsrc, info.rho_le)
        nz === :lofted || return (; x, y, xc=x, yc=y, tolc=fill(tol, length(x)), groups=[1:length(x)], exact=true, what)
        xst = [(1 - cos(pi * i / nsrc)) / 2 for i in 0:nsrc]; keep = findall(xst .>= 0.005)
        cx, cy, rho, th5 = NACA66Mod.le_circle(tau, f); a0 = th5 + pi
        al = a0 .- collect(range(-lephi, lephi; length=lepts)) .* (pi / 180)              # lower side first
        xc = vcat(reverse(xl[keep]), cx .+ rho .* cos.(al), xu[keep]); yc = vcat(reverse(yl[keep]), cy .+ rho .* sin.(al), yu[keep])
        tolc = vcat(fill(tol, length(keep)), fill(tolle, lepts), fill(tol, length(keep)))
        what *= @sprintf("; lofted nose: %d ordinates per surface at x >= 0.005 within %.0e, the leading-edge circle (radius %.6f, centre (%.6f, %.6f), slope line %.3f deg) at %d points within +-%.0f deg of the tip within %.0e, faired between",
                         length(keep), tol, rho, cx, cy, rad2deg(th5), lepts, lephi, tolle)
        nk = length(keep); return (; x, y, xc, yc, tolc, groups=[1:nk, nk+1:nk+lepts, nk+lepts+1:2nk+lepts], exact=true, what)
    elseif startswith(src, "naca4:")
        a = CMeshGen.naca4_points(parse(Int, split(src, ':')[2]); n=2nsrc + 1); x, y = collect(a.x), collect(a.y)
        return (; x, y, xc=x, yc=y, tolc=fill(tol, length(x)), groups=[1:length(x)], exact=true, what="NACA 4-digit formula $(split(src, ':')[2]) (CMeshGen.naca4_points), $(2nsrc + 1) points")
    elseif endswith(src, ".jls")
        r = deserialize(src); hasproperty(r, :spline) || error(src, " holds no spline")
        x, y = spline_samples(SplineDesign(r.spline.p, r.spline.U, r.spline.P); m)
        return (; x, y, xc=x, yc=y, tolc=fill(tol, length(x)), groups=[1:length(x)], exact=true, what="the stored spline of " * src)
    else
        af = CMeshGen.read_airfoil_dat(src); x, y = collect(af.x), collect(af.y)
        return (; x, y, xc=x, yc=y, tolc=fill(tol, length(x)), groups=[1:length(x)], exact=false, what="the coordinate file " * src * " (its stations within tol; resampled through a cubic for the knots)")
    end
end
"The curvature of a point sequence by three-point circles (positive where the outline, run lower TE -> nose -> upper TE, is convex)."
function circ_kappa(x, y)
    k = zeros(length(x))
    for i in 2:length(x)-1
        ax_, ay_ = x[i] - x[i-1], y[i] - y[i-1]; bx, by = x[i+1] - x[i], y[i+1] - y[i]; cx, cy = x[i+1] - x[i-1], y[i+1] - y[i-1]
        k[i] = -2 * (ax_ * by - ay_ * bx) / (hypot(ax_, ay_) * hypot(bx, by) * hypot(cx, cy))
    end
    k[1] = k[2]; k[end] = k[end-1]; k
end
"""(11 Dec 2026, review finding 3) The distances of the constraint points from the curve S, measured independently of the fit (no foot point or
parameter of fit_faired is used): for each point the nearest of m uniform samples of the curve within w of the point's chord-length
position along the constraint polyline, then Newton steps on the squared distance kept within the samples on either side; the distance is
the smaller of the sample's and the refined point's (both points of the curve: an upper bound of the distance to the curve)."""
function band_check(S, xc, yc; m=400001, w=0.05)
    us = collect(range(0.0, 1.0; length=m)); Q = basis_matrix(S.U, S.p, ncp(S), us) * S.P; c = polyarc(xc, yc); c ./= c[end]; d = zeros(length(xc))
    for i in eachindex(xc)
        a = searchsortedfirst(us, c[i] - w); b = searchsortedlast(us, c[i] + w)
        e2 = (view(Q, a:b, 1) .- xc[i]) .^ 2 .+ (view(Q, a:b, 2) .- yc[i]) .^ 2; j = a - 1 + argmin(e2); ds = sqrt(minimum(e2))
        ul = us[max(j - 1, 1)]; uh = us[min(j + 1, m)]; u = us[j]
        for _ in 1:50
            C = curve_ders(S, u, 2); dx = C[1, 1] - xc[i]; dy = C[1, 2] - yc[i]
            f = dx * C[2, 1] + dy * C[2, 2]; fp = C[2, 1]^2 + C[2, 2]^2 + dx * C[3, 1] + dy * C[3, 2]
            fp > 0 || break
            un = clamp(u - f / fp, ul, uh); abs(un - u) < 1e-15 && (u = un; break); u = un
        end
        px, py = curve_point(S, u); d[i] = min(ds, hypot(px - xc[i], py - yc[i]))
    end
    d
end
sp = source_points(src); ax, ay, exact, what = sp.x, sp.y, sp.exact, sp.what
hypot(ax[1] - ax[end], ay[1] - ay[end]) < 1e-9 || error("a sharp trailing edge is needed (the end points are ", hypot(ax[1] - ax[end], ay[1] - ay[end]), " apart)")
xf, yf = exact ? (ax, ay) : dense_resample(ax, ay)                                # the fit's points: the exact ones, or a cubic resample
ends = ((ax[1], ay[1]), (ax[end], ay[end]))
Sc, dc = spline_fit(xf, yf; p, ends, ncp=ncpk, ratio, dropup)                      # the design form alone (the transonic optimiser's)
t0 = time(); Sf, rep = fair ? fit_faired(xf, yf, Sc.U, p; ends, tol, refine, xc=sp.xc, yc=sp.yc, tolc=sp.tolc, energy, anchor, outer) : fit_refined(xf, yf, Sc.U, p; ends, tol, xs=ax, ys=ay)
ml = ml_build(Sf, Sc.U)
# the section's own curvature against the base's, and the fairness of both
# (11 Dec 2026, review finding 8) against the CONSTRAINT points (for a lofted nose: the ordinates and the leading-edge circle, not the
# provisional fill nose that only seeds the knots), three-point circles within each smooth piece; an end constraint point that is not the
# trailing edge keeps its own foot point (constraint_params)
ksrc = vcat([circ_kappa(sp.xc[g], sp.yc[g]) for g in sp.groups]...)
pin1 = hypot(sp.xc[1] - ends[1][1], sp.yc[1] - ends[1][2]) < 1e-14; pinn = hypot(sp.xc[end] - ends[2][1], sp.yc[end] - ends[2][2]) < 1e-14
ub = constraint_params(Sf, sp.xc, sp.yc, pin1, pinn; w=0.05); kbase = [spline_kappa(Sf, u) for u in ub]
dind = band_check(Sf, sp.xc, sp.yc); ratio_ind = maximum(dind ./ sp.tolc)
le = spline_le(Sf); km = kappa_max(Sf); ku = range(0.0, 1.0; length=40001); kb = [spline_kappa(Sf, u) for u in ku]
nextr(k) = count(i -> (k[i] - k[i-1]) * (k[i+1] - k[i]) < 0 && abs(k[i+1] - k[i]) + abs(k[i] - k[i-1]) > 1e-9, 2:length(k)-1)
nose = findall(i -> sp.xc[i] < 0.02, eachindex(sp.xc)); aft = findall(i -> sp.xc[i] >= 0.02, eachindex(sp.xc))
xk = [curve_point(Sf, u)[1] for u in ku]
ext_mid = count(i -> (kb[i] - kb[i-1]) * (kb[i+1] - kb[i]) < 0 && abs(kb[i+1] - kb[i]) + abs(kb[i] - kb[i-1]) > 1e-9 && 0.1 <= xk[i] <= 0.95, 2:length(kb)-1)
relk(sel) = maximum(abs(kbase[i] - ksrc[i]) / max(abs(ksrc[i]), 1.0) for i in sel)
@printf("%s\n   design form alone (%d control points): largest distance %.2e chord\n", what, ncp(Sc), dc)
@printf("   base: degree %d, %d control points after %d knot rounds (%.0f s): largest distance %.2e chord over the fit points, %.2e over the section's points (tol %.0e)\n",
        Sf.p, ncp(Sf), rep.rounds, time() - t0, rep.dmax, rep.dsrc, tol)
fair && let o = rep.outer, sel = unique(vcat(1:min(3, length(rep.outer)), max(1, length(rep.outer) - 2):length(rep.outer)))
    @printf("   fairing (%s): knots placed for %.1e (reached %.2e); %d constraint points, largest distance over its tolerance %.4f (foot points) and %.4f (independent check); energy %.6f of the first fit's\n",
            rep.energy == :mvc ? @sprintf("minimum variation of curvature, anchor mu %.2e", rep.mu) : "third-derivative energy", refine * tol, rep.refine_dmax, length(sp.xc), rep.ratio, ratio_ind, rep.energy_ratio)
    @printf("   fairing stop: %s (first-order step %.2e of the band, required <= %.0e); %d passes: %d accepted, %d rejected (%d refused above ratio 1); %d quadratic programmes not converged, %d interior-point iterations in all; BLAS threads %d; passes %s\n",
            rep.stop, rep.final_step, rep.steptol, rep.passes, rep.accepted, rep.rejected, rep.refused, rep.qp_nonconverged, sum(h -> h.qp_iterations, o), rep.threads,
            join([@sprintf("%d: (step %.1e ratio %.4f energy %.6f qp %d%s%s)", k, o[k].step, o[k].ratio, o[k].energy, o[k].qp_iterations, o[k].qp_converged ? "" : " NOT CONVERGED", o[k].firstorder ? " first-order" : (o[k].accepted ? "" : " rejected")) for k in sel], " "))
end
fair || @printf("   position fit: largest distance over the tolerance %.4f (independent check)\n", ratio_ind)
@printf("   base: leading edge x %+.4e y %+.6f; largest curvature %.2f (radius %.6f) at x/c %.5f; the section's points: largest curvature %.2f (radius %.6f)\n",
        le.x, le.y, abs(km[2]), 1 / abs(km[2]), curve_point(Sf, km[1])[1], maximum(abs, ksrc), 1 / maximum(abs, ksrc))
@printf("   curvature of the base against the constraint points' (three-point circles within each smooth piece): largest relative difference ahead of x/c 0.02 %.2e, behind %.2e; extrema of the base's curvature along the curve %d (%d in x/c 0.1-0.95)\n",
        isempty(nose) ? NaN : relk(nose), isempty(aft) ? NaN : relk(aft), nextr(kb), ext_mid)
@printf("   design: %d control points (%d variables) on the knots of sp_ncp %d, sp_ratio %.2f, sp_dropup %d, embedded in the base's %d knots exactly (refinement matrix %d x %d)\n",
        ncp_design(ml), length(ml.free), ncpk, ratio, dropup, length(Sf.U), size(ml.T)...)
# (11 Dec 2026, review finding 3) the gate: nothing is written unless every constraint point lies within its tolerance by the independent
# check and, for a faired base, the fairing stopped on its first-order test
# (a function, so that the test can reach both refusals: second review S1; spline_multilevel_test.jl, test G1)
function define_gate(ratio_ind, fair, stop)
    gate = String[]
    ratio_ind <= 1 || push!(gate, @sprintf("a constraint point lies %.4f of its tolerance from the base (independent check)", ratio_ind))
    fair && stop !== :converged && push!(gate, "the fairing stopped on " * string(stop) * ", not on its first-order test")
    gate
end
gate = define_gate(ratio_ind, fair, fair ? rep.stop : :position_fit)
isempty(gate) || error("spline_define: refused to write " * out * ": " * join(gate, "; "))
qx, qy = spline_samples(Sf; m)
serialize(out * ".jls", ml_definition(ml; source=src, provenance=what, exact, tol, fit=(dmax=rep.dmax, dsrc=rep.dsrc, rounds=rep.rounds, design_alone=dc,
    faired=fair, refine=(fair ? refine : 1.0), ratio=(fair ? rep.ratio : NaN), energy_ratio=(fair ? rep.energy_ratio : 1.0), ncons=length(sp.xc),
    ratio_independent=ratio_ind, stop=(fair ? rep.stop : :position_fit), passes=(fair ? rep.passes : 0), accepted=(fair ? rep.accepted : 0),
    rejected=(fair ? rep.rejected : 0), refused=(fair ? rep.refused : 0), qp_nonconverged=(fair ? rep.qp_nonconverged : 0),
    final_step=(fair ? rep.final_step : NaN), steptol=(fair ? rep.steptol : NaN), mu=(fair ? rep.mu : NaN), nu=(fair ? rep.nu : NaN),
    Pfirst=(fair ? rep.Pfirst : nothing),                                           # the first curve (the anchor's reference: continuation, test F2)
    threads=(blas=BLAS.get_num_threads(), julia=Threads.nthreads()), seconds=time() - t0, curvature_extrema=nextr(kb), curvature_extrema_x01_095=ext_mid,
    command=COMMAND),
    keys=(spline_degree=p, sp_ncp=ncpk, sp_ratio=ratio, sp_dropup=dropup), le=(x=le.x, y=le.y, u=le.u), radius_min=1 / abs(km[2]), samples=length(qx),
    written="spline_define.jl, 11 Dec 2026 (fairing review fixes)"))
open(out * ".dat", "w") do io
    println(io, "# The one parametrisation (spline_define.jl, 11 Dec 2026): base B-spline of degree ", Sf.p, ", ", ncp(Sf), " control points, within ", @sprintf("%.1e", rep.dsrc), " chord of")
    println(io, "# ", what)
    println(io, "# definition ", basename(out), ".jls; dense sample of the base, lower trailing edge -> nose -> upper trailing edge, ", length(qx), " points")
    for i in eachindex(qx); @printf(io, "%.15f %.15f\n", qx[i], qy[i]); end
end
# the canonical record: the definition read back by the shared module, written as JSON, read again and compared exactly
Bdef = CMeshGen.read_airfoil_spline(out * ".jls"); CMeshGen.write_airfoil_spline_json(out * ".json", Bdef)
Bj = CMeshGen.read_airfoil_spline(out * ".json")
(Bj.p == Bdef.p && Bj.U == Bdef.U && Bj.P == Bdef.P && Bj.design.Uc == Bdef.design.Uc && Bj.design.free == Bdef.design.free) ||
    error("the JSON record does not read back exactly")
@printf("wrote %s.jls, %s.json (read back exactly) and %s.dat (%d points)\n", out, out, out, length(qx))
if num("check", 1) > 0                                                           # the marched mesh of the AC75 keys round the dense sample
    af2 = CMeshGen.read_airfoil_dat(out * ".dat")
    r2 = CMeshGen.marched_airfoil_mesh(af2; n_foil=Int(num("nfoil", 256)), n_wake=96, n_normal=128, dn1=2e-6, alpha_deg=0.0, far=30.0, te_ds=5e-4, wake_aspect=100.0)
    M = r2.mesh; wx = M.X[M.NIW+1:M.NIW+M.NIF+1, 1]; wy = M.Y[M.NIW+1:M.NIW+M.NIF+1, 1]
    u2 = point_params(Sf, wx, wy); B2 = basis_matrix(Sf.U, Sf.p, ncp(Sf), u2) * Sf.P; d = hypot.(B2[:, 1] .- wx, B2[:, 2] .- wy)
    @printf("   check: marched mesh (%d x %d) round the sample: its %d wall nodes lie at most %.2e chord from the base curve (mean %.1e)\n", M.NI, M.NJ, length(wx), maximum(d), sum(d) / length(d))
    r3 = CMeshGen.marched_airfoil_mesh(Bj; n_foil=Int(num("nfoil", 256)), n_wake=96, n_normal=128, dn1=2e-6, alpha_deg=0.0, far=30.0, te_ds=5e-4, wake_aspect=100.0)
    M3 = r3.mesh; iw3 = M3.NIW+1:M3.NIW+M3.NIF+1
    on = all(CMeshGen.bspline_point(Bj, r3.info.wall_u[k]) == (M3.X[iw3[k], 1], M3.Y[iw3[k], 1]) for k in eachindex(iw3))
    @printf("   check: marched mesh on the definition itself (%d x %d, smallest cell area %.2e): every wall node is the curve's point at its parameter: %s\n", M3.NI, M3.NJ, r3.info.area_min, on)
end
