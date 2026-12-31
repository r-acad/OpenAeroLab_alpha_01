# W1.10 battery, group C: the CAD round trip. An extended copy of validation/ks_paper_20261114/stage21_design/nurbs_cad_check.jl
# (7 Dec 2026): the same structural checks, with (1) 20001 sample points per curve instead of 2001 and (2) the reverse direction
# added: points of the defining curve projected onto OpenCascade's curve by OpenCascade's own closest-point search. Several files
# per call (one Gmsh session); one RESULT line per file:
#   RESULT <file> fwd <mm> rev <mm> struct <number of failed structural checks> curves <n on the design curve>
#   julia --startup-file=no --project=<Gmsh environment> cad_roundtrip.jl <definition.json> <file.stp|.igs> <span mm> [...more triples]
# Chord 1000 mm. The Gmsh environment: TEMP_DELETEABLE/gmsh_check (env and depot; gmsh 4.15.2 with OpenCascade).
using Gmsh, Printf
const PUBLIC = get(ENV, "LUDWIG_PUBLIC_ROOT", normpath(joinpath(@__DIR__, "..", "..", "..", "01_PUBLIC_PROJECT_REPOSITORY")))
include(joinpath(PUBLIC, "apps", "airfoil_web", "src", "geometry", "nurbs_airfoil.jl"))
const N = AirfoilNurbs
const chord = 1000.0
const NS = 20001
numbers(s) = [parse(Float64, m.match) for m in eachmatch(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?", s)]
function read_definition(file)
    t = read(file, String)
    p = parse(Int, match(r"\"degree\"\s*:\s*(\d+)", t).captures[1])
    U = numbers(match(r"\"knots\"\s*:\s*\[([^\]]*)\]", t).captures[1])
    c = numbers(match(r"\"control_points\"\s*:\s*\[((?:\s*\[[^\]]*\]\s*,?)+)\]", t).captures[1])
    N.definition(Dict{String,Any}("degree"=>p, "knots"=>U, "control_points"=>[[c[2k-1], c[2k]] for k in 1:length(c)÷2]))
end
function tet_volume()
    tg, co, _ = gmsh.model.mesh.getNodes(); Xn = Dict(tg[k] => co[3k-2:3k] for k in eachindex(tg))
    et, _, en = gmsh.model.mesh.getElements(3); V = 0.0; n = 0
    for (k, t) in enumerate(et)
        t == 4 || continue
        for e in 1:4:length(en[k])
            a, b, c, d = Xn[en[k][e]], Xn[en[k][e+1]], Xn[en[k][e+2]], Xn[en[k][e+3]]; u_ = b .- a; v_ = c .- a; w_ = d .- a
            V += abs(u_[1] * (v_[2] * w_[3] - v_[3] * w_[2]) - u_[2] * (v_[1] * w_[3] - v_[3] * w_[1]) + u_[3] * (v_[1] * w_[2] - v_[2] * w_[1])) / 6; n += 1
        end
    end
    V, n
end
"Forward: largest distance (mm) of NS points of the OpenCascade curve `tag` from the design curve (foot points), in the plane."
function curve_distance(S, tag)
    lo, hi = gmsh.model.getParametrizationBounds(1, tag)
    us = collect(range(lo[1], hi[1]; length=NS)); v = gmsh.model.getValue(1, tag, us)
    X = v[1:3:end] ./ chord; Y = v[2:3:end] ./ chord
    t0 = 1 .- (us .- lo[1]) ./ (hi[1] - lo[1])                                 # the CAD curve runs the other way round
    tf = N.foot_params(S, X, Y, t0)
    maximum(k -> hypot(N.curve_point(S, tf[k])[1] - X[k], N.curve_point(S, tf[k])[2] - Y[k]), eachindex(X)) * chord, v[3]
end
"Reverse: largest distance (mm) of NS points of the design curve from the OpenCascade curve `tag` (OpenCascade's closest point)."
function reverse_distance(S, tag, z)
    d = 0.0
    for u in range(0.0, 1.0; length=NS)
        p = N.curve_point(S, u); q = [p[1] * chord, p[2] * chord, z]
        cp, _ = gmsh.model.getClosestPoint(1, tag, q)
        d = max(d, sqrt((cp[1] - q[1])^2 + (cp[2] - q[2])^2 + (cp[3] - q[3])^2))
    end
    d
end
function check_file(deffile, file, span)
    S = N.normalised(read_definition(deffile))[1]; step = occursin(r"\.(stp|step)$"i, file); open_te = N.te_gap(S) > 1e-9
    nfail = Ref(0); check(name, ok, detail) = (println("  ", ok ? "PASS " : "FAIL ", name, ": ", detail); ok || (nfail[] += 1))
    gap = N.te_gap(S) * chord; c = N.curvature_samples(S; m=40001); len = c.s[end] * chord
    A = abs(sum(c.x[k] * c.y[mod1(k + 1, end)] - c.x[mod1(k + 1, end)] * c.y[k] for k in eachindex(c.x))) / 2 * chord^2
    gmsh.model.add(basename(file)); gmsh.model.occ.importShapes(file); gmsh.model.occ.synchronize()
    cs = gmsh.model.getEntities(1); fs = gmsh.model.getEntities(2); vs = gmsh.model.getEntities(3); bb = gmsh.model.getBoundingBox(-1, -1)
    println(basename(file), ": ", S.name, ", degree ", S.p, ", ", N.ncp(S), " control points, trailing edge ", open_te ? @sprintf("open %.4f mm", gap) : "closed",
        "; chord ", chord, " mm, span ", span, " mm; OpenCascade reads ", length(cs), " curves, ", length(fs), " faces, ", length(vs), " volumes")
    lens = [gmsh.model.occ.getMass(1, e[2]) for e in cs]; on = [e[2] for (e, l) in zip(cs, lens) if abs(l - len) < 1e-6 * len]
    check("section curve present", !isempty(on), "$(length(on)) curve(s) of length $(round(len; digits=6)) mm")
    fwd = NaN; rev = NaN
    if !isempty(on)
        fz = [curve_distance(S, t) for t in on]; fwd = maximum(first.(fz))
        rev = maximum(reverse_distance(S, t, fz[k][2]) for (k, t) in enumerate(on))
        @printf("  deviation: forward (CAD -> design) %.3e mm, reverse (design -> CAD, OpenCascade closest point) %.3e mm, %d curve(s), %d points each\n", fwd, rev, length(on), NS)
    end
    open_te && check("base segment", any(l -> abs(l - gap) < 1e-9, lens), @sprintf("%.9f mm", gap))
    if span > 0
        farea = sort([gmsh.model.occ.getMass(2, f[2]) for f in fs])
        want = sort(step ? (open_te ? [A, A, len * span, gap * span] : [A, A, len * span]) : (open_te ? [len * span, gap * span] : [len * span]))
        check(step ? "one volume with $(length(want)) faces" : "$(length(want)) surface(s)", length(fs) == length(want) && length(vs) == (step ? 1 : 0), "$(length(vs)) volumes, $(length(fs)) faces")
        length(farea) == length(want) && check("face areas", maximum(abs.(farea .- want) ./ want) < 2e-3, "$(round.(farea; digits=3)) vs $(round.(want; digits=3)) mm2 (OpenCascade's own quadrature)")
        if step && length(vs) == 1
            gmsh.option.setNumber("Mesh.MeshSizeMax", 0.012 * max(chord, span)); gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 24)
            gmsh.model.mesh.generate(3); Vm, ntet = tet_volume()
            check("closed solid, volume = area x span", ntet > 0 && abs(Vm - A * span) / (A * span) < 2e-3, @sprintf("%d tetrahedra, %.6g vs %.6g mm3 (%+.3f %%)", ntet, Vm, A * span, 100 * (Vm / (A * span) - 1)))
        end
        check("bounding box", abs(bb[6] - span) < 1e-3 && abs(bb[3]) < 1e-3 && abs(bb[4] - chord) < 0.5, @sprintf("x %.3f..%.3f y %.3f..%.3f z %.3f..%.3f", bb[1], bb[4], bb[2], bb[5], bb[3], bb[6]))
    else
        check("section curve only", length(cs) == (open_te ? 2 : 1) && isempty(vs), "$(length(cs)) curves")
    end
    # Descriptive, added after the first run (READING deviation D8): the same checks with the curves identified by their SAMPLED
    # length (200001 points of OpenCascade's own evaluation) and the face areas from a fine surface mesh, because OpenCascade's
    # mass-property quadrature (getMass) proved inexact on the degree-5 curve of S2 (-0.14 %) and on the side face of S3 (+0.38 %).
    nam = Ref(0); acheck(name, ok, detail) = (println("  amended ", ok ? "PASS " : "FAIL ", name, ": ", detail); ok || (nam[] += 1))
    function slen(tag)
        lo, hi = gmsh.model.getParametrizationBounds(1, tag); v = gmsh.model.getValue(1, tag, collect(range(lo[1], hi[1]; length=200001)))
        sum(sqrt((v[3k+1] - v[3k-2])^2 + (v[3k+2] - v[3k-1])^2 + (v[3k+3] - v[3k])^2) for k in 1:200000)
    end
    sl = [slen(e[2]) for e in cs]; on2 = [e[2] for (e, l) in zip(cs, sl) if abs(l - len) < 1e-6 * len]
    acheck("section curve present (sampled length)", !isempty(on2), "$(length(on2)) curve(s); sampled lengths $(round.(sl; digits=6)) mm vs $(round(len; digits=6)) mm")
    fwd2 = NaN; rev2 = NaN
    if !isempty(on2)
        fz = [curve_distance(S, t) for t in on2]; fwd2 = maximum(first.(fz)); rev2 = maximum(reverse_distance(S, t, fz[k][2]) for (k, t) in enumerate(on2))
        @printf("  amended deviation: forward %.3e mm, reverse %.3e mm, %d curve(s)\n", fwd2, rev2, length(on2))
    end
    open_te && acheck("base segment (sampled length)", any(l -> abs(l - gap) < 1e-9, sl), @sprintf("%.9f mm", gap))
    if span > 0
        want = sort(step ? (open_te ? [A, A, len * span, gap * span] : [A, A, len * span]) : (open_te ? [len * span, gap * span] : [len * span]))
        acheck(step ? "one volume with $(length(want)) faces" : "$(length(want)) surface(s)", length(fs) == length(want) && length(vs) == (step ? 1 : 0), "$(length(vs)) volumes, $(length(fs)) faces")
        gmsh.model.mesh.clear(); gmsh.option.setNumber("Mesh.MeshSizeMax", 2.0); gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 60)
        gmsh.model.mesh.generate(2)
        marea = Float64[]
        for f in fs
            et, _, en = gmsh.model.mesh.getElements(2, f[2]); tg, co, _ = gmsh.model.mesh.getNodes(2, f[2], true, false)
            X = Dict(tg[k] => co[3k-2:3k] for k in eachindex(tg)); a = 0.0
            for (k, t) in enumerate(et)
                t == 2 || continue
                for e in 1:3:length(en[k])
                    p, q, r = X[en[k][e]], X[en[k][e+1]], X[en[k][e+2]]; u = q .- p; v = r .- p
                    a += 0.5 * sqrt((u[2] * v[3] - u[3] * v[2])^2 + (u[3] * v[1] - u[1] * v[3])^2 + (u[1] * v[2] - u[2] * v[1])^2)
                end
            end
            push!(marea, a)
        end
        sort!(marea)
        length(marea) == length(want) && acheck("face areas (surface mesh, 2 mm)", maximum(abs.(marea .- want) ./ want) < 2e-3, "$(round.(marea; digits=3)) vs $(round.(want; digits=3)) mm2")
        acheck("bounding box", abs(bb[6] - span) < 1e-3 && abs(bb[3]) < 1e-3 && abs(bb[4] - chord) < 0.5, "as above")
    else
        acheck("section curve only", length(cs) == (open_te ? 2 : 1) && isempty(vs), "$(length(cs)) curves")
    end
    gmsh.model.remove()
    @printf("RESULT %s fwd %.3e rev %.3e struct %d curves %d\n", basename(file), fwd, rev, nfail[], length(on))
    @printf("AMENDED %s fwd %.3e rev %.3e struct %d curves %d\n", basename(file), fwd2, rev2, nam[], length(on2))
end
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
for k in 1:3:length(ARGS)
    try
        check_file(ARGS[k], ARGS[k+1], parse(Float64, ARGS[k+2]))
    catch e
        println("RESULT ", basename(ARGS[k+1]), " ERROR ", first(sprint(showerror, e), 200))
    end
    flush(stdout)
end
gmsh.finalize()
