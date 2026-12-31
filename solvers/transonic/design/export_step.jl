# Stage 21 (development notes section 117, 30 Nov 2026; the user: "Building option 1 with nurbs and step export"): the design curve of a
# param=spline iteration written as STEP (ISO 10303-21, application protocol AP214), the curve itself and not a fit of points: a
# B_SPLINE_CURVE_WITH_KNOTS (a NURBS curve with unit weights; degree, control points and knots as stored, 17 significant digits), in
# millimetres for the chord length given.
#   <prefix>_curve.stp   the outline as a closed wireframe curve in the plane z = 0 (lower trailing edge -> nose -> upper trailing edge);
#   <prefix>_wing.stp    with span=<mm> > 0: a straight wing segment of that span as a solid (MANIFOLD_SOLID_BREP: the side face a
#                        SURFACE_OF_LINEAR_EXTRUSION of the curve, two planar end faces, one seam edge at the trailing edge);
#   <prefix>_points.dat  dense points of the curve at unit chord (a title line, upper trailing edge -> nose -> lower), for panel codes.
# Pure Julia, no packages. No personal data in the header (author and organisation left empty).
#   julia --startup-file=no export_step.jl <opt/<tag>/iter_NN.jls> <out prefix> [chord=1000] [span=0] [name=<title>]
using Serialization, Printf, Dates
include(joinpath(@__DIR__, "..", "..", "shared", "curves", "spline_core.jl"))

r = deserialize(ARGS[1]); haskey(r, :spline) || error(ARGS[1], " holds no design curve (not a param=spline iteration)")
prefix = ARGS[2]; kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[3:end])
chord = parse(Float64, get(kv, "chord", "1000")); span = parse(Float64, get(kv, "span", "0"))
title = replace(get(kv, "name", splitext(basename(prefix))[1]), r"[^A-Za-z0-9_.+-]" => "_")   # (review) no quote can break a STEP string
S = SplineDesign(r.spline.p, r.spline.U, copy(r.spline.P))

"A STEP real: always a point and an upper-case exponent."
fr(v) = @sprintf("%.16E", v)
"Distinct knots and their multiplicities."
function knot_runs(U)
    ks = Float64[]; ms = Int[]
    for u in U
        (!isempty(ks) && u == ks[end]) ? (ms[end] += 1) : (push!(ks, u); push!(ms, 1))
    end
    ks, ms
end
mutable struct Writer; lines::Vector{String}; n::Int; end
"Add an entity; returns its reference #n."
ent!(w::Writer, s) = (w.n += 1; push!(w.lines, "#$(w.n)=$(s);"); "#$(w.n)")
refs(v) = "(" * join(v, ",") * ")"

"The header, the product structure and the units and context (millimetre, radian, steradian; uncertainty 1e-7 mm). Returns the context reference and the product-definition-shape reference."
function preamble!(w, name)
    ac = ent!(w, "APPLICATION_CONTEXT('automotive design')")
    ent!(w, "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,$ac)")
    pc = ent!(w, "PRODUCT_CONTEXT('',$ac,'mechanical')")
    pr = ent!(w, "PRODUCT('$name','$name','',($pc))")
    ent!(w, "PRODUCT_RELATED_PRODUCT_CATEGORY('part',\$,($pr))")
    pf = ent!(w, "PRODUCT_DEFINITION_FORMATION('','',$pr)")
    pdc = ent!(w, "PRODUCT_DEFINITION_CONTEXT('part definition',$ac,'design')")
    pd = ent!(w, "PRODUCT_DEFINITION('design','',$pf,$pdc)")
    pds = ent!(w, "PRODUCT_DEFINITION_SHAPE('','',$pd)")
    lu = ent!(w, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))")
    au = ent!(w, "(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT(\$,.RADIAN.))")
    su = ent!(w, "(NAMED_UNIT(*)SI_UNIT(\$,.STERADIAN.)SOLID_ANGLE_UNIT())")
    um = ent!(w, "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),$lu,'distance_accuracy_value','confusion accuracy')")
    ctx = ent!(w, "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(($um))GLOBAL_UNIT_ASSIGNED_CONTEXT(($lu,$au,$su))REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY'))")
    ctx, pds
end
"The world axis placement."
function world_axis!(w)
    o = ent!(w, "CARTESIAN_POINT('',(0.,0.,0.))"); dz = ent!(w, "DIRECTION('',(0.,0.,1.))"); dx = ent!(w, "DIRECTION('',(1.,0.,0.))")
    ent!(w, "AXIS2_PLACEMENT_3D('',$o,$dz,$dx)")
end
"The curve with control points P (n x 2, millimetres) in the plane z, degree p, knots U."
function bspline!(w, P, U, p, z, name)
    pts = [ent!(w, "CARTESIAN_POINT('',($(fr(P[j, 1])),$(fr(P[j, 2])),$(fr(z))))") for j in 1:size(P, 1)]
    ks, ms = knot_runs(U); closed = hypot(P[1, 1] - P[end, 1], P[1, 2] - P[end, 2]) < 1e-9 * maximum(abs, P) ? ".T." : ".F."
    ent!(w, "B_SPLINE_CURVE_WITH_KNOTS('$name',$p,$(refs(pts)),.UNSPECIFIED.,$closed,.F.,$(refs(string.(ms))),$(refs(fr.(ks))),.UNSPECIFIED.)")
end
"Write the file: header, data, end."
function write_step(path, w, desc)
    open(path, "w") do io
        println(io, "ISO-10303-21;"); println(io, "HEADER;")
        println(io, "FILE_DESCRIPTION(('$desc'),'2;1');")
        println(io, "FILE_NAME('$(basename(path))','$(Dates.format(now(UTC), "yyyy-mm-ddTHH:MM:SS"))',(''),(''),'LUDWIG stage 21 export_step.jl','LUDWIG','');")
        println(io, "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));"); println(io, "ENDSEC;"); println(io, "DATA;")
        foreach(l -> println(io, l), w.lines)
        println(io, "ENDSEC;"); println(io, "END-ISO-10303-21;")
    end
    println("wrote ", path)
end

Pmm = S.P .* chord; p = S.p; U = S.U
sharp = hypot(Pmm[1, 1] - Pmm[end, 1], Pmm[1, 2] - Pmm[end, 2]) < 1e-9 * chord
um, km = kappa_max(S); le = spline_le(S)
desc = @sprintf("%s: clamped B-spline of degree %d, %d control points, chord %.6g mm; smallest radius of curvature %.6f chord", title, p, size(Pmm, 1), chord, 1 / abs(km))

# 1. the curve (wireframe)
w = Writer(String[], 0); ctx, pds = preamble!(w, title); ax = world_axis!(w)
cv = bspline!(w, Pmm, U, p, 0.0, title)
gcs = ent!(w, "GEOMETRIC_CURVE_SET('',($cv))")
sr = ent!(w, "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('$title',($ax,$gcs),$ctx)")
ent!(w, "SHAPE_DEFINITION_REPRESENTATION($pds,$sr)")
write_step(prefix * "_curve.stp", w, desc)

# 2. the wing segment (solid): the curve reversed (upper trailing edge -> nose -> lower, counter-clockwise seen from +z) so that the
# extrusion's own normal points outwards; one vertex at each end of the trailing-edge seam; needs a sharp trailing edge
if span > 0
    sharp || error("the solid needs a sharp trailing edge (the curve's end points coincide)")
    Pr = Pmm[end:-1:1, :]; Ur = reverse(1 .- U)                                            # C(1 - u): the same curve, the other way round
    w = Writer(String[], 0); ctx, pds = preamble!(w, title); ax = world_axis!(w)
    cb = bspline!(w, Pr, Ur, p, 0.0, title * " root"); ct = bspline!(w, Pr, Ur, p, span, title * " tip")
    pt0 = ent!(w, "CARTESIAN_POINT('',($(fr(Pr[1, 1])),$(fr(Pr[1, 2])),0.))"); pt1 = ent!(w, "CARTESIAN_POINT('',($(fr(Pr[1, 1])),$(fr(Pr[1, 2])),$(fr(span))))")
    v0 = ent!(w, "VERTEX_POINT('',$pt0)"); v1 = ent!(w, "VERTEX_POINT('',$pt1)")
    dz = ent!(w, "DIRECTION('',(0.,0.,1.))"); dx = ent!(w, "DIRECTION('',(1.,0.,0.))"); vz = ent!(w, "VECTOR('',$dz,$(fr(span)))")
    ln = ent!(w, "LINE('',$pt0,$vz)")
    eb = ent!(w, "EDGE_CURVE('',$v0,$v0,$cb,.T.)"); et = ent!(w, "EDGE_CURVE('',$v1,$v1,$ct,.T.)"); es = ent!(w, "EDGE_CURVE('',$v0,$v1,$ln,.T.)")
    oe(e, s) = ent!(w, "ORIENTED_EDGE('',*,*,$e,$s)")
    # side: u along the curve, v along the span; the loop counter-clockwise in (u, v): root forward, seam up, tip back, seam down
    side_loop = ent!(w, "EDGE_LOOP('',($(oe(eb, ".T.")),$(oe(es, ".T.")),$(oe(et, ".F.")),$(oe(es, ".F."))))")
    srf = ent!(w, "SURFACE_OF_LINEAR_EXTRUSION('',$cb,$vz)")
    f_side = ent!(w, "ADVANCED_FACE('',($(ent!(w, "FACE_OUTER_BOUND('',$side_loop,.T.)"))),$srf,.T.)")
    # root (z = 0, outward normal -z): the plane's normal +z, the face reversed, its loop the root edge reversed
    o0 = ent!(w, "CARTESIAN_POINT('',(0.,0.,0.))"); pl0 = ent!(w, "PLANE('',$(ent!(w, "AXIS2_PLACEMENT_3D('',$o0,$dz,$dx)")))")
    root_loop = ent!(w, "EDGE_LOOP('',($(oe(eb, ".F."))))")
    f_root = ent!(w, "ADVANCED_FACE('',($(ent!(w, "FACE_OUTER_BOUND('',$root_loop,.T.)"))),$pl0,.F.)")
    # tip (z = span, outward normal +z)
    o1 = ent!(w, "CARTESIAN_POINT('',(0.,0.,$(fr(span))))"); pl1 = ent!(w, "PLANE('',$(ent!(w, "AXIS2_PLACEMENT_3D('',$o1,$dz,$dx)")))")
    tip_loop = ent!(w, "EDGE_LOOP('',($(oe(et, ".T."))))")
    f_tip = ent!(w, "ADVANCED_FACE('',($(ent!(w, "FACE_OUTER_BOUND('',$tip_loop,.T.)"))),$pl1,.T.)")
    sh = ent!(w, "CLOSED_SHELL('',($f_root,$f_tip,$f_side))"); msb = ent!(w, "MANIFOLD_SOLID_BREP('$title',$sh)")
    sr = ent!(w, "ADVANCED_BREP_SHAPE_REPRESENTATION('$title',($ax,$msb),$ctx)")
    ent!(w, "SHAPE_DEFINITION_REPRESENTATION($pds,$sr)")
    write_step(prefix * "_wing.stp", w, desc * @sprintf("; straight wing segment, span %.6g mm", span))
end

# 3. dense points at unit chord (upper trailing edge -> nose -> lower)
xs, ys = spline_samples(S; m=400)
open(prefix * "_points.dat", "w") do io
    println(io, uppercase(title))
    for k in length(xs):-1:1; @printf(io, "%.12f %.12f\n", xs[k], ys[k]); end
end
println("wrote ", prefix, "_points.dat (", length(xs), " points)")
@printf("curve: degree %d, %d control points, %d knots; chord %.6g mm; leading edge (%.3e, %.6f) chord; smallest radius of curvature %.6f chord (%.4f mm) at x/c %.4f; trailing edge %s\n",
    p, size(Pmm, 1), length(U), chord, le.x, le.y, 1 / abs(km), chord / abs(km), curve_point(S, um)[1], sharp ? "sharp" : "open")
