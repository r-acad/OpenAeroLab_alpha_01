# CAD export of the designer's section curve (nurbs_airfoil.jl): STEP (ISO 10303-21, application protocol AP214) and IGES 5.3.
# The curve itself is written, not a fit of points: degree, knots and control points as stored (17 significant digits), in
# millimetres for the chord length given.
#   span = 0   the section in the plane z = 0: the B-spline curve, and a straight segment across an open trailing edge;
#   span > 0   a straight extrusion of that section along z. STEP: a closed solid (MANIFOLD_SOLID_BREP: the side face a
#              SURFACE_OF_LINEAR_EXTRUSION of the curve, a plane base face for an open trailing edge, two plane end faces).
#              IGES: surfaces only (tabulated cylinders, entity 122, of the curve and of the base segment; no end caps).
# Pure Julia, no packages. No personal data in the headers (author and organisation are left empty).
module AirfoilNurbsExport
using Printf, Dates
using ..AirfoilNurbs: NurbsCurve, ncp, te_gap, report

export step_text, iges_text, dat_text

const SHARP = 1e-9

"The design curve in the CAD order (upper trailing edge -> nose -> lower trailing edge, counter-clockwise seen from +z), in millimetres."
function cad_curve(S::NurbsCurve, chord_mm)
    P = S.P[end:-1:1, :] .* chord_mm; U = reverse(1 .- S.U)                    # C(1 - u): the same curve, the other way round
    U[1:S.p+1] .= 0.0; U[end-S.p:end] .= 1.0
    if te_gap(S) <= SHARP                                                       # a closed edge: identical end points
        m = (P[1, :] .+ P[end, :]) ./ 2; P[1, :] .= m; P[end, :] .= m
    end
    P, U
end
"Distinct knots and their multiplicities."
function knot_runs(U)
    ks = Float64[]; ms = Int[]
    for u in U
        (!isempty(ks) && u == ks[end]) ? (ms[end] += 1) : (push!(ks, u); push!(ms, 1))
    end
    ks, ms
end
function check_sizes(chord_mm, span_mm)
    isfinite(chord_mm) && 1e-3 <= chord_mm <= 1e6 || throw(ArgumentError("The chord must be from 0.001 to 1,000,000 mm"))
    isfinite(span_mm) && 0 <= span_mm <= 1e7 || throw(ArgumentError("The span must be from 0 to 10,000,000 mm (0 writes the section only)"))
end
description(S, chord_mm, span_mm) = @sprintf("%s: B-spline section of degree %d, %d control points, chord %.6g mm, trailing edge %s%s",
    S.name, S.p, ncp(S), chord_mm, te_gap(S) <= SHARP ? "closed" : @sprintf("open %.6g mm", te_gap(S) * chord_mm),
    span_mm > 0 ? @sprintf(", extruded %.6g mm", span_mm) : "")

# ---- STEP -----------------------------------------------------------------------------------------------------------------------

"A STEP real: always a point and an upper-case exponent."
fr(v) = @sprintf("%.16E", v)
mutable struct StepWriter; lines::Vector{String}; n::Int; end
"Add an entity; returns its reference #n."
ent!(w::StepWriter, s) = (w.n += 1; push!(w.lines, "#$(w.n)=$(s);"); "#$(w.n)")
refs(v) = "(" * join(v, ",") * ")"

"The product structure and the units and context (millimetre, radian, steradian; uncertainty 1e-7 mm). Returns the context and the product-definition-shape references."
function step_preamble!(w, name)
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
point!(w, x, y, z) = ent!(w, "CARTESIAN_POINT('',($(fr(x)),$(fr(y)),$(fr(z))))")
"The curve with control points P (n x 2, millimetres) in the plane z, degree p, knots U."
function step_bspline!(w, P, U, p, z, name)
    pts = [point!(w, P[j, 1], P[j, 2], z) for j in 1:size(P, 1)]
    ks, ms = knot_runs(U); closed = P[1, :] == P[end, :] ? ".T." : ".F."
    ent!(w, "B_SPLINE_CURVE_WITH_KNOTS('$name',$p,$(refs(pts)),.UNSPECIFIED.,$closed,.F.,$(refs(string.(ms))),$(refs(fr.(ks))),.UNSPECIFIED.)")
end

"""The STEP file of the section (span_mm = 0) or of its straight extrusion as a solid (span_mm > 0), as text. `timestamp` is the
header's time stamp (default: now, UTC)."""
function step_text(S::NurbsCurve; chord_mm::Real=1000.0, span_mm::Real=0.0, timestamp::AbstractString=Dates.format(now(UTC), "yyyy-mm-ddTHH:MM:SS"))
    check_sizes(chord_mm, span_mm)
    P, U = cad_curve(S, chord_mm); p = S.p; n = size(P, 1); name = S.name; sharp = P[1, :] == P[end, :]
    w = StepWriter(String[], 0); ctx, pds = step_preamble!(w, name)
    o = point!(w, 0.0, 0.0, 0.0); dz = ent!(w, "DIRECTION('',(0.,0.,1.))"); dx = ent!(w, "DIRECTION('',(1.,0.,0.))")
    ax = ent!(w, "AXIS2_PLACEMENT_3D('',$o,$dz,$dx)")
    if span_mm == 0
        cv = step_bspline!(w, P, U, p, 0.0, name); items = [cv]
        if !sharp                                                               # the base: lower end back to the upper end
            push!(items, ent!(w, "POLYLINE('$name trailing edge',($(point!(w, P[n, 1], P[n, 2], 0.0)),$(point!(w, P[1, 1], P[1, 2], 0.0))))"))
        end
        gcs = ent!(w, "GEOMETRIC_CURVE_SET('',$(refs(items)))")
        sr = ent!(w, "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('$name',($ax,$gcs),$ctx)")
        ent!(w, "SHAPE_DEFINITION_REPRESENTATION($pds,$sr)")
    else
        L = Float64(span_mm)
        cb = step_bspline!(w, P, U, p, 0.0, name * " root"); ct = step_bspline!(w, P, U, p, L, name * " tip")
        vz = ent!(w, "VECTOR('',$dz,$(fr(L)))")
        oe(e, s) = ent!(w, "ORIENTED_EDGE('',*,*,$e,$s)")
        bound(loop) = ent!(w, "FACE_OUTER_BOUND('',$loop,.T.)")
        srf = ent!(w, "SURFACE_OF_LINEAR_EXTRUSION('',$cb,$vz)")
        pl0 = ent!(w, "PLANE('',$ax)")
        o1 = point!(w, 0.0, 0.0, L); pl1 = ent!(w, "PLANE('',$(ent!(w, "AXIS2_PLACEMENT_3D('',$o1,$dz,$dx)")))")
        if sharp                                                                # one vertex at each end of the trailing-edge seam
            pa0 = point!(w, P[1, 1], P[1, 2], 0.0); pa1 = point!(w, P[1, 1], P[1, 2], L)
            v0 = ent!(w, "VERTEX_POINT('',$pa0)"); v1 = ent!(w, "VERTEX_POINT('',$pa1)")
            ln = ent!(w, "LINE('',$pa0,$vz)")
            eb = ent!(w, "EDGE_CURVE('',$v0,$v0,$cb,.T.)"); et = ent!(w, "EDGE_CURVE('',$v1,$v1,$ct,.T.)"); es = ent!(w, "EDGE_CURVE('',$v0,$v1,$ln,.T.)")
            # side: u along the curve, v along the span; the loop counter-clockwise in (u, v): root forward, seam up, tip back, seam down
            side_loop = ent!(w, "EDGE_LOOP('',($(oe(eb, ".T.")),$(oe(es, ".T.")),$(oe(et, ".F.")),$(oe(es, ".F."))))")
            f_side = ent!(w, "ADVANCED_FACE('',($(bound(side_loop))),$srf,.T.)")
            f_root = ent!(w, "ADVANCED_FACE('',($(bound(ent!(w, "EDGE_LOOP('',($(oe(eb, ".F."))))")))),$pl0,.F.)")
            f_tip = ent!(w, "ADVANCED_FACE('',($(bound(ent!(w, "EDGE_LOOP('',($(oe(et, ".T."))))")))),$pl1,.T.)")
            faces = [f_root, f_tip, f_side]
        else
            # A: the upper end (the curve's start), B: the lower end; 0 the root (z = 0), 1 the tip (z = span)
            pa0 = point!(w, P[1, 1], P[1, 2], 0.0); pb0 = point!(w, P[n, 1], P[n, 2], 0.0)
            pa1 = point!(w, P[1, 1], P[1, 2], L); pb1 = point!(w, P[n, 1], P[n, 2], L)
            va0 = ent!(w, "VERTEX_POINT('',$pa0)"); vb0 = ent!(w, "VERTEX_POINT('',$pb0)")
            va1 = ent!(w, "VERTEX_POINT('',$pa1)"); vb1 = ent!(w, "VERTEX_POINT('',$pb1)")
            g = hypot(P[1, 1] - P[n, 1], P[1, 2] - P[n, 2]); ex = (P[1, 1] - P[n, 1]) / g; ey = (P[1, 2] - P[n, 2]) / g   # B -> A
            dd = ent!(w, "DIRECTION('',($(fr(ex)),$(fr(ey)),0.))"); vd = ent!(w, "VECTOR('',$dd,$(fr(g)))")
            la = ent!(w, "LINE('',$pa0,$vz)"); lb = ent!(w, "LINE('',$pb0,$vz)")
            lc0 = ent!(w, "LINE('',$pb0,$vd)"); lc1 = ent!(w, "LINE('',$pb1,$vd)")
            eb = ent!(w, "EDGE_CURVE('',$va0,$vb0,$cb,.T.)"); et = ent!(w, "EDGE_CURVE('',$va1,$vb1,$ct,.T.)")
            ea = ent!(w, "EDGE_CURVE('',$va0,$va1,$la,.T.)"); ebs = ent!(w, "EDGE_CURVE('',$vb0,$vb1,$lb,.T.)")
            ec0 = ent!(w, "EDGE_CURVE('',$vb0,$va0,$lc0,.T.)"); ec1 = ent!(w, "EDGE_CURVE('',$vb1,$va1,$lc1,.T.)")
            # side: root forward (A0 -> B0), up at B, tip back (B1 -> A1), down at A
            side_loop = ent!(w, "EDGE_LOOP('',($(oe(eb, ".T.")),$(oe(ebs, ".T.")),$(oe(et, ".F.")),$(oe(ea, ".F."))))")
            f_side = ent!(w, "ADVANCED_FACE('',($(bound(side_loop))),$srf,.T.)")
            # base: the plane through B0 with the outward normal (B -> A) x z, reference direction B -> A; the loop B0 -> A0 -> A1 -> B1
            dn = ent!(w, "DIRECTION('',($(fr(ey)),$(fr(-ex)),0.))")
            plb = ent!(w, "PLANE('',$(ent!(w, "AXIS2_PLACEMENT_3D('',$pb0,$dn,$dd)")))")
            base_loop = ent!(w, "EDGE_LOOP('',($(oe(ec0, ".T.")),$(oe(ea, ".T.")),$(oe(ec1, ".F.")),$(oe(ebs, ".F."))))")
            f_base = ent!(w, "ADVANCED_FACE('',($(bound(base_loop))),$plb,.T.)")
            # root (outward normal -z): the plane's normal +z, the face reversed; tip (outward normal +z)
            root_loop = ent!(w, "EDGE_LOOP('',($(oe(ec0, ".F.")),$(oe(eb, ".F."))))")
            f_root = ent!(w, "ADVANCED_FACE('',($(bound(root_loop))),$pl0,.F.)")
            tip_loop = ent!(w, "EDGE_LOOP('',($(oe(et, ".T.")),$(oe(ec1, ".T."))))")
            f_tip = ent!(w, "ADVANCED_FACE('',($(bound(tip_loop))),$pl1,.T.)")
            faces = [f_root, f_tip, f_side, f_base]
        end
        sh = ent!(w, "CLOSED_SHELL('',$(refs(faces)))"); msb = ent!(w, "MANIFOLD_SOLID_BREP('$name',$sh)")
        sr = ent!(w, "ADVANCED_BREP_SHAPE_REPRESENTATION('$name',($ax,$msb),$ctx)")
        ent!(w, "SHAPE_DEFINITION_REPRESENTATION($pds,$sr)")
    end
    io = IOBuffer()
    println(io, "ISO-10303-21;"); println(io, "HEADER;")
    println(io, "FILE_DESCRIPTION(('$(description(S, chord_mm, span_mm))'),'2;1');")
    println(io, "FILE_NAME('$name.stp','$timestamp',(''),(''),'LUDWIG Airfoil Lab','LUDWIG Airfoil Lab','');")
    println(io, "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));"); println(io, "ENDSEC;"); println(io, "DATA;")
    foreach(l -> println(io, l), w.lines)
    println(io, "ENDSEC;"); println(io, "END-ISO-10303-21;")
    String(take!(io))
end

# ---- IGES -----------------------------------------------------------------------------------------------------------------------

"An IGES real in double precision: a point and a D exponent."
ir(v) = replace(@sprintf("%.15E", v), "E" => "D")
"An IGES string (Hollerith form)."
ih(s) = string(ncodeunits(s), "H", s)

"Lay delimited values out in lines of at most `width` columns; the last value ends with ';'."
function iges_lines(values, width)
    lines = String[]; cur = ""
    for (k, v) in enumerate(values)
        tok = v * (k == length(values) ? ";" : ",")
        while ncodeunits(tok) > width                                           # a long string: cut it (a Hollerith string may span lines)
            room = width - ncodeunits(cur)
            room > 0 && (cur *= tok[1:room]; tok = tok[room+1:end])
            push!(lines, cur); cur = ""
        end
        if ncodeunits(cur) + ncodeunits(tok) > width
            push!(lines, cur); cur = ""
        end
        cur *= tok
    end
    isempty(cur) || push!(lines, cur)
    lines
end

"""The IGES file of the section (span_mm = 0) or of its straight extrusion as surfaces (span_mm > 0), as text: a rational B-spline
curve (entity 126, polynomial form), a line (110) across an open trailing edge, and tabulated cylinders (122) for the extrusion.
`timestamp` is the header's time stamp as yyyymmdd.HHMMSS (default: now, UTC)."""
function iges_text(S::NurbsCurve; chord_mm::Real=1000.0, span_mm::Real=0.0, timestamp::AbstractString=Dates.format(now(UTC), "yyyymmdd.HHMMSS"))
    check_sizes(chord_mm, span_mm)
    P, U = cad_curve(S, chord_mm); p = S.p; n = size(P, 1); name = S.name; sharp = P[1, :] == P[end, :]; L = Float64(span_mm)
    # entities: (type, form, status, label, parameter values); pointers to other entities are written as Symbols (:e1, :e2, ...)
    ents = Tuple{Int,Int,String,String,Vector{Any}}[]
    sub = L > 0 ? "00010000" : "00000000"                                       # the directrices of the surfaces are subordinate entities
    k126 = Any[string(n - 1), string(p), "1", sharp ? "1" : "0", "1", "0"]
    append!(k126, ir.(U)); append!(k126, ir.(ones(n)))
    for j in 1:n; append!(k126, [ir(P[j, 1]), ir(P[j, 2]), ir(0.0)]); end
    append!(k126, [ir(0.0), ir(1.0), ir(0.0), ir(0.0), ir(1.0)])
    push!(ents, (126, 0, sub, "SECTION", k126))
    if !sharp
        push!(ents, (110, 0, sub, "TE", Any[ir(P[n, 1]), ir(P[n, 2]), ir(0.0), ir(P[1, 1]), ir(P[1, 2]), ir(0.0)]))
    end
    if L > 0
        push!(ents, (122, 0, "00000000", "SKIN", Any[:e1, ir(P[1, 1]), ir(P[1, 2]), ir(L)]))
        sharp || push!(ents, (122, 0, "00000000", "BASE", Any[:e2, ir(P[n, 1]), ir(P[n, 2]), ir(L)]))
    end
    de(k) = 2k - 1                                                              # directory sequence number of entity k
    plines = Vector{String}[]
    for (k, e) in enumerate(ents)
        vals = String[string(e[1])]
        for v in e[5]
            push!(vals, v isa Symbol ? string(de(parse(Int, String(v)[2:end]))) : String(v))
        end
        push!(plines, iges_lines(vals, 64))
    end
    out = String[]
    rec(text, letter, seq) = push!(out, rpad(text, 72) * letter * lpad(string(seq), 7))
    # start section
    start = ["LUDWIG Airfoil Lab: " * description(S, chord_mm, span_mm)]
    slines = String[]
    for s in start, i in 1:72:ncodeunits(s); push!(slines, s[i:min(i + 71, ncodeunits(s))]); end
    foreach(((i, s),) -> rec(s, "S", i), enumerate(slines))
    # global section
    maxc = max(maximum(abs, P), L)
    gvals = ["1H,", "1H;", ih(name), ih(name * ".igs"), ih("LUDWIG Airfoil Lab"), ih("1"), "32", "38", "6", "308", "15", ih(name), ir(1.0), "2", ih("MM"),
        "1", ir(0.1), ih(timestamp), ir(1e-7), ir(maxc), "", "", "11", "0", ih(timestamp)]
    glines = iges_lines(gvals, 72)
    foreach(((i, s),) -> rec(s, "G", i), enumerate(glines))
    # directory entries
    f8(v) = lpad(string(v), 8)
    pstart = 1
    for (k, e) in enumerate(ents)
        np = length(plines[k])
        rec(f8(e[1]) * f8(pstart) * f8(0) * f8(0) * f8(0) * f8(0) * f8(0) * f8(0) * e[3], "D", de(k))
        rec(f8(e[1]) * f8(0) * f8(0) * f8(np) * f8(e[2]) * " "^8 * " "^8 * lpad(first(e[4], 8), 8) * f8(0), "D", de(k) + 1)
        pstart += np
    end
    # parameter data
    pseq = 0
    for (k, e) in enumerate(ents), s in plines[k]
        pseq += 1; push!(out, rpad(s, 64) * " " * lpad(string(de(k)), 7) * "P" * lpad(string(pseq), 7))
    end
    rec("S" * lpad(string(length(slines)), 7) * "G" * lpad(string(length(glines)), 7) * "D" * lpad(string(2 * length(ents)), 7) * "P" * lpad(string(pseq), 7), "T", 1)
    all(l -> ncodeunits(l) == 80, out) || error("IGES writer: a record is not 80 columns")
    join(out, "\n") * "\n"
end

"The section's points as an XFOIL coordinate file (a title line, then x y from the upper trailing edge round the nose to the lower)."
function dat_text(S::NurbsCurve, x, y)
    io = IOBuffer(); println(io, uppercase(S.name))
    for k in eachindex(x); @printf(io, "%.12f %.12f\n", x[k], y[k]); end
    String(take!(io))
end

end # module
