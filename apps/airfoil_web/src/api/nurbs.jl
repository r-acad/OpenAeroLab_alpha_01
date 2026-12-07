# The NURBS section designer's routes (geometry/nurbs_airfoil.jl, geometry/nurbs_export.jl). Every route takes and returns JSON.
#   POST /api/airfoil/nurbs/fit            a definition fitted to a section (an airfoil source, coordinates, or another definition)
#   POST /api/airfoil/nurbs/trailing-edge  the definition with its trailing edge closed or opened to a thickness
#   POST /api/airfoil/nurbs/apply          the section for the solvers: the definition at unit chord and its coordinates
#   POST /api/airfoil/nurbs/export         a file as text: the definition (json), STEP, IGES or coordinates (dat)
# A designed section travels to the solvers as an embedded coordinate source (kind "dat") that also carries its definition under
# "nurbs"; _nurbs_checked keeps the two consistent.
const NURBS_BODY_LIMIT = 2 * 1024 * 1024
const NURBS_OUTLINE_INTERVALS = 200

function _nurbs_body(req)
    length(req.body) <= NURBS_BODY_LIMIT || throw(ArgumentError("The request exceeds 2 MB"))
    data = try JSON3.read(String(copy(req.body)), Dict{String,Any}) catch
        throw(ArgumentError("The request is not valid JSON"))
    end
    data isa AbstractDict || throw(ArgumentError("The request must be a map"))
    data
end
_nurbs_number(data, key, default) = (v = get(data, key, nothing); v === nothing ? default :
    v isa Real && !(v isa Bool) && isfinite(v) ? Float64(v) : throw(ArgumentError("$key must be a number")))
function _nurbs_integer(data, key, default)
    v = get(data, key, nothing); v === nothing && return default
    v isa Real && !(v isa Bool) && isfinite(v) && v == round(v) || throw(ArgumentError("$key must be a whole number"))
    Int(v)
end
"The curve of a request: its `nurbs` definition, renamed by `name` when that is given."
function _nurbs_curve(data)
    haskey(data, "nurbs") || throw(ArgumentError("The request carries no NURBS definition"))
    S = AirfoilNurbs.definition(data["nurbs"])
    name = get(data, "name", nothing)
    name isa AbstractString && !isempty(strip(name)) ? AirfoilNurbs.NurbsCurve(S.p, S.U, S.P, AirfoilNurbs.safe_name(name)) : S
end
_nurbs_id(S) = first(S.name, 124) * ".dat"

"The embedded coordinate source of a curve already at unit chord."
function _nurbs_airfoil(S)
    x, y = AirfoilNurbs.outline(S; n=NURBS_OUTLINE_INTERVALS)
    try
        AirfoilJXBackend._validate_dat_contour(x, y)
    catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("The designed outline is not a valid section: " * err.msg))
    end
    Dict{String,Any}("kind"=>"dat", "id"=>_nurbs_id(S), "coordinates"=>Dict("x"=>x, "y"=>y), "nurbs"=>AirfoilNurbs.definition_dict(S))
end

"""The definition carried by an embedded coordinate source, checked against its coordinates (they must be the definition's own
outline, so that a saved study or job cannot pair a definition with another section's points)."""
function _nurbs_checked(nurbs, coordinates)
    S = AirfoilNurbs.definition(nurbs)
    x, y = AirfoilNurbs.outline(S; n=NURBS_OUTLINE_INTERVALS)
    cx, cy = coordinates["x"], coordinates["y"]
    length(cx) == length(x) && maximum(abs, cx .- x) <= 1e-9 && maximum(abs, cy .- y) <= 1e-9 ||
        throw(ArgumentError("The NURBS definition does not match the section's coordinates; apply the design again in the designer"))
    AirfoilNurbs.definition_dict(S)
end

function _nurbs_fit(data)
    degree = _nurbs_integer(data, "degree", 4); count = _nurbs_integer(data, "control_points", 15)
    ratio = get(data, "ratio", nothing) === nothing ? nothing : _nurbs_number(data, "ratio", 3.0)
    used = ratio === nothing ? AirfoilNurbs.default_ratio(degree, count) : ratio
    if haskey(data, "nurbs")
        S0 = _nurbs_curve(data)
        S, deviation = AirfoilNurbs.refit(S0; degree=degree, ncp=count, ratio=ratio)
        source = "the current design"
    else
        if haskey(data, "coordinates")
            c = AirfoilJXBackend.study_coordinates(data["coordinates"]); x, y = c["x"], c["y"]
            name = get(data, "name", "section")
        else
            foil = get(data, "airfoil", nothing)
            foil isa AbstractDict || throw(ArgumentError("Give an airfoil source, coordinates or a NURBS definition to fit"))
            resolved = AirfoilJXBackend.resolve_airfoil(Dict{String,Any}(String(k)=>v for (k, v) in foil))
            x, y = resolved.airfoil.x, resolved.airfoil.y
            name = get(data, "name", resolved.airfoil.name)
        end
        name isa AbstractString || throw(ArgumentError("name must be text"))
        S, deviation = AirfoilNurbs.fit_outline(x, y; degree=degree, ncp=count, ratio=ratio, name=name)
        source = "the section's $(length(x)) points"
    end
    Dict{String,Any}("ok"=>true, "nurbs"=>AirfoilNurbs.definition_dict(S), "fit_error"=>deviation, "ratio"=>used,
        "report"=>AirfoilNurbs.report(S),
        "message"=>@sprintf("Fitted to %s: order %d, %d control points, %d interior knots, knot growth ratio %.3g; largest deviation %.1e chord.",
            source, degree + 1, count, count - degree - 1, used, deviation))
end

function _nurbs_trailing_edge(data)
    # The thickness is given in chords. The designer's definition may be slightly off unit chord while it is being edited, and
    # opening a base that is not square to the x axis moves the trailing edge's x a little: two passes settle the chord.
    S0 = _nurbs_curve(data); thickness = _nurbs_number(data, "thickness", 0.0)
    _, scale = AirfoilNurbs.normalised(S0); S = AirfoilNurbs.set_trailing_edge(S0, thickness / scale)
    for _ in 1:2
        _, scale = AirfoilNurbs.normalised(S); S = AirfoilNurbs.set_trailing_edge(S0, thickness / scale)
    end
    _, scale = AirfoilNurbs.normalised(S); gap = AirfoilNurbs.te_gap(S) * scale
    Dict{String,Any}("ok"=>true, "nurbs"=>AirfoilNurbs.definition_dict(S), "report"=>AirfoilNurbs.report(S),
        "message"=>gap <= 1e-9 ? "Trailing edge closed (sharp)." : @sprintf("Trailing edge open: thickness %.5f chord.", gap))
end

function _nurbs_apply(data)
    S, scale = AirfoilNurbs.normalised(_nurbs_curve(data))
    foil = _nurbs_airfoil(S); r = AirfoilNurbs.report(S)
    Dict{String,Any}("ok"=>true, "airfoil"=>foil, "nurbs"=>foil["nurbs"], "scale"=>scale, "report"=>r,
        "message"=>@sprintf("%s: order %d, %d control points; %d outline points at unit chord; nose radius %s chord; trailing edge %s.",
            S.name, S.p + 1, AirfoilNurbs.ncp(S), length(foil["coordinates"]["x"]),
            r["nose_radius"] === nothing ? "n/a" : @sprintf("%.5f", r["nose_radius"]),
            r["te_closed"] ? "closed" : @sprintf("open %.5f chord", r["te_thickness"])))
end

function _nurbs_export(data)
    format = lowercase(String(get(data, "format", "")))
    format in ("json", "step", "iges", "dat") || throw(ArgumentError("format must be json, step, iges or dat"))
    S, _ = AirfoilNurbs.normalised(_nurbs_curve(data))
    chord = _nurbs_number(data, "chord_mm", 1000.0); span = _nurbs_number(data, "span_mm", 0.0)
    if format == "json"
        text = JSON3.write(AirfoilNurbs.definition_dict(S)); file = S.name * ".nurbs.json"; note = "the definition at unit chord"
    elseif format == "dat"
        x, y = AirfoilNurbs.outline(S; n=NURBS_OUTLINE_INTERVALS)
        text = AirfoilNurbsExport.dat_text(S, x, y); file = S.name * ".dat"; note = "$(length(x)) points at unit chord"
    elseif format == "step"
        text = AirfoilNurbsExport.step_text(S; chord_mm=chord, span_mm=span); file = S.name * ".stp"
        note = span > 0 ? @sprintf("solid, chord %.6g mm, span %.6g mm", chord, span) : @sprintf("section curve, chord %.6g mm", chord)
    else
        text = AirfoilNurbsExport.iges_text(S; chord_mm=chord, span_mm=span); file = S.name * ".igs"
        note = span > 0 ? @sprintf("surfaces, chord %.6g mm, span %.6g mm", chord, span) : @sprintf("section curve, chord %.6g mm", chord)
    end
    Dict{String,Any}("ok"=>true, "filename"=>file, "text"=>text, "message"=>"Exported $file ($note).")
end

function _airfoil_nurbs_route(req, path)
    try
        String(req.method) == "POST" || return _study_json(405, Dict("ok"=>false, "error"=>"Use POST"))
        data = _nurbs_body(req)
        payload = path == "/api/airfoil/nurbs/fit" ? _nurbs_fit(data) :
                  path == "/api/airfoil/nurbs/trailing-edge" ? _nurbs_trailing_edge(data) :
                  path == "/api/airfoil/nurbs/apply" ? _nurbs_apply(data) :
                  path == "/api/airfoil/nurbs/export" ? _nurbs_export(data) : nothing
        payload === nothing && return _study_json(404, Dict("ok"=>false, "error"=>"Unknown NURBS route"))
        return _study_json(200, payload)
    catch err
        err isa ArgumentError && return _study_json(400, Dict("ok"=>false, "error"=>err.msg))
        err isa LinearAlgebra.PosDefException || err isa LinearAlgebra.SingularException ?
            (return _study_json(400, Dict("ok"=>false, "error"=>"The fit is singular: too many control points for this shape, or knots too close together"))) : rethrow()
    end
end
