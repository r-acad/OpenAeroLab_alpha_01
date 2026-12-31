# Hand-off between the Airfoil Lab NURBS designer and the adjoint optimiser of stage 21 (7 Dec 2026; the user: "The nurbs definition
# will be passed to the adjoint optimizer. Add a feature to export iges and step files of the manually designed (and optimized)
# airfoils"). The two sides use the same curve: one clamped B-spline (a NURBS curve with unit weights) from the lower trailing edge
# round the nose to the upper trailing edge, knots on [0, 1]. The designer's file is the definition record (schema
# org.ludwig.airfoil-nurbs: degree, knots, control points); the optimiser's is the `spline` entry (p, U, P) of an iteration file.
#
#   to-optimiser <definition.json> <out prefix> [close=true] [keep=true]
#       <prefix>.jls   a record holding spline = (p, U, P): the file of the optimiser's key splinefrom
#       <prefix>.dat   the outline of the same curve at unit chord (401 points), for the start mesh
#       The curve is brought to unit chord as the designer does it (keep=true: left exactly as the file gives it). The optimiser
#       needs a sharp trailing edge and degree 4 or more: an open edge is an error unless close=true closes it by the designer's wedge.
#       Start the optimiser with  param=spline splinefrom=<prefix>.jls splinekeep=true spline_degree=<degree>  to keep the designer's
#       knots and control points (the start mesh's trailing-edge nodes must lie on the curve's ends: build it from <prefix>.dat),
#       or without splinekeep to let the optimiser place its own knots on the same shape.
#   from-iteration <opt/<tag>/iter_NN.jls> <out prefix> [name=<title>] [chord=1000] [span=0]
#       <prefix>.nurbs.json  the definition as the iteration stores it (opens in the designer: "Open definition...")
#       <prefix>.stp, <prefix>.igs   STEP AP214 and IGES 5.3 of the curve at unit chord scaled to chord mm (span > 0: the extruded
#                                    solid in STEP, its surfaces in IGES), written by the app's own exporter
#       <prefix>.dat         the outline at unit chord
#   check <definition.json | iter_NN.jls>   the app's evaluation of the curve against the optimiser's (spline_core.jl)
#
#   julia --startup-file=no --project=<public repo>/third_party/JXfoil nurbs_definition.jl <command> ...
using Serialization, Printf, JSON3
include(joinpath(@__DIR__, "..", "..", "shared", "curves", "spline_core.jl"))
const PUBLIC = get(ENV, "LUDWIG_PUBLIC_ROOT", normpath(joinpath(@__DIR__, "..", "..", "..")))
include(joinpath(PUBLIC, "apps", "airfoil_web", "src", "geometry", "nurbs_airfoil.jl"))
include(joinpath(PUBLIC, "apps", "airfoil_web", "src", "geometry", "nurbs_export.jl"))
const N = AirfoilNurbs

options(args) = Dict(String(split(a, '='; limit=2)[1]) => String(split(a, '='; limit=2)[2]) for a in args if occursin('=', a))
"The curve of a definition file (the record itself, or a saved request or study part that holds it under \"nurbs\")."
function read_definition(file)
    data = JSON3.read(read(file, String), Dict{String,Any})
    N.definition(get(data, "nurbs", data) isa AbstractDict && haskey(data, "nurbs") ? data["nurbs"] : data)
end
"The curve of an optimiser iteration."
function read_iteration(file, name)
    r = deserialize(file); haskey(r, :spline) || error(file, " holds no design curve (not a param=spline iteration)")
    N.definition(N.definition_dict(N.NurbsCurve(r.spline.p, Float64.(r.spline.U), Matrix{Float64}(r.spline.P), N.safe_name(name))))
end
"Largest difference between the app's and the optimiser's evaluation of the same (p, U, P): position and curvature."
function agreement(S)
    T = SplineDesign(S.p, copy(S.U), copy(S.P)); dp = 0.0; dk = 0.0
    for u in range(0.0, 1.0; length=4001)
        a = N.curve_point(S, u); b = curve_point(T, u); dp = max(dp, hypot(a[1] - b[1], a[2] - b[2]))
        ka = N.kappa(S, u); kb = spline_kappa(T, u); dk = max(dk, abs(abs(ka) - abs(kb)) / (1 + abs(ka)))
    end
    dp, dk
end
function describe(S)
    r = N.report(S); dp, dk = agreement(S)
    @printf("%s: order %d (degree %d), %d control points, %d interior knots\n", S.name, S.p + 1, S.p, N.ncp(S), N.ncp(S) - S.p - 1)
    @printf("  chord %.9f, leading edge (%.3e, %.3e), trailing edge %s\n", r["chord"], r["leading_edge"]["x"], r["leading_edge"]["y"],
        r["te_closed"] ? "closed" : @sprintf("open %.6f", r["te_thickness"]))
    @printf("  thickness %.4f at x/c %.3f, nose radius %s, smallest radius %s, area %.6f\n", r["max_thickness"], r["max_thickness_x"],
        r["nose_radius"] === nothing ? "n/a" : @sprintf("%.5f", r["nose_radius"]), r["min_radius"] === nothing ? "n/a" : @sprintf("%.5f", r["min_radius"]), r["area"])
    @printf("  app evaluation against the optimiser's: position %.1e chord, curvature %.1e (relative)\n", dp, dk)
    dp < 1e-12 && dk < 1e-9 || error("the two evaluations of the curve disagree")
    nothing
end
write_text(file, text) = (write(file, text); println("wrote ", file))

function to_optimiser(file, prefix, kv)
    S = read_definition(file)
    get(kv, "keep", "false") == "true" || (S = N.normalised(S)[1])
    if N.te_gap(S) > 1e-9
        get(kv, "close", "false") == "true" || error(@sprintf("the trailing edge is open (%.6f chord) and the optimiser needs a sharp one: close it in the designer, or pass close=true", N.te_gap(S)))
        S = N.set_trailing_edge(S, 0.0); println("trailing edge closed by the designer's wedge")
    end
    S.p >= 4 || error("the optimiser needs degree 4 or more (order 5 or more); this curve has degree ", S.p, ": raise the order in the designer")
    S.P[end, :] .= S.P[1, :]                                                            # one trailing-edge point, exactly
    describe(S)
    serialize(prefix * ".jls", (spline=(p=S.p, U=copy(S.U), P=copy(S.P)), source=abspath(file), name=S.name)); println("wrote ", prefix, ".jls")
    x, y = N.outline(S; n=200); write_text(prefix * ".dat", AirfoilNurbsExport.dat_text(S, x, y))
    @printf("optimiser keys: param=spline splinefrom=%s splinekeep=true spline_degree=%d   (start mesh from %s)\n", abspath(prefix * ".jls"), S.p, abspath(prefix * ".dat"))
end

function from_iteration(file, prefix, kv)
    S = read_iteration(file, get(kv, "name", basename(prefix)))
    chord = parse(Float64, get(kv, "chord", "1000")); span = parse(Float64, get(kv, "span", "0"))
    describe(S)
    write_text(prefix * ".nurbs.json", JSON3.write(N.definition_dict(S)))
    Sn = N.normalised(S)[1]
    write_text(prefix * ".stp", AirfoilNurbsExport.step_text(Sn; chord_mm=chord, span_mm=span))
    write_text(prefix * ".igs", AirfoilNurbsExport.iges_text(Sn; chord_mm=chord, span_mm=span))
    x, y = N.outline(Sn; n=200); write_text(prefix * ".dat", AirfoilNurbsExport.dat_text(Sn, x, y))
end

function main(args)
    isempty(args) && error("usage: nurbs_definition.jl to-optimiser|from-iteration|check ...  (see the header)")
    cmd = args[1]; kv = options(args[2:end]); pos = [a for a in args[2:end] if !occursin('=', a)]
    if cmd == "to-optimiser"
        length(pos) == 2 || error("to-optimiser <definition.json> <out prefix> [close=true] [keep=true]"); to_optimiser(pos[1], pos[2], kv)
    elseif cmd == "from-iteration"
        length(pos) == 2 || error("from-iteration <iter_NN.jls> <out prefix> [name=] [chord=1000] [span=0]"); from_iteration(pos[1], pos[2], kv)
    elseif cmd == "check"
        length(pos) == 1 || error("check <definition.json | iter_NN.jls>")
        describe(endswith(lowercase(pos[1]), ".jls") ? read_iteration(pos[1], splitext(basename(pos[1]))[1]) : read_definition(pos[1]))
    else
        error("unknown command ", cmd)
    end
end
main(ARGS)
