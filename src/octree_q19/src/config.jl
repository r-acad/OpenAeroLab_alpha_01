# The case configuration: the app's `basic:` / `advanced:` YAML as apps/ludwig_web/src/aero/case.jl writes it, plus
# the `octree_q19:` block of DESIGN.md section 10. Everything the run needs is derived here once: the mesh spec,
# the placement of the STL, the lattice scaling, the boundary faces, the outputs. Hashes of the config and STL bind
# the mesh file to the case.
using YAML

Base.@kwdef struct FlowSpec
    density::Float64 = 1.225
    nu::Float64 = 1.5e-5              # kinematic viscosity, m^2/s
    sound::Float64 = 343.0            # physical speed of sound (reported only; the lattice is athermal)
    velocity::Float64 = 30.0          # inlet speed, m/s
    alpha_deg::Float64 = 0.0
    beta_deg::Float64 = 0.0
end

Base.@kwdef struct Numerics
    hrr_sigma::Float64 = 0.98         # share of the measured second-order moments in the hybrid recursive-regularised collision; 1 = none from velocity gradients
    sgs::Symbol = :wale               # :wale | :smagorinsky | :vreman | :none
    c_wale::Float64 = 0.5
    c_smagorinsky::Float64 = 0.1
    u_lattice::Float64 = 0.08
    body_force::NTuple{3,Float64} = (0.0, 0.0, 0.0)   # uniform force per unit volume, lattice units of the finest level (channel tests)
end

Base.@kwdef struct WallSpec
    wall_function::Bool = false
    sampling::Symbol = :normal_1      # :cell | :normal_1 | :normal_2
    filter_steps::Int = 50            # exponential time average of the wall-model outputs, in steps of the cell's level
    pressure_gradient::Bool = false
end

struct Plane
    normal::Symbol                    # :x, :y or :z
    position_m::Float64
    tag::String
end

Base.@kwdef struct OutputSpec
    steps::Int = 1000                 # coarse steps
    output_every::Int = 1000          # volume output cadence, coarse steps
    slice_every::Int = 100
    startup_slices::Bool = false     # optional step-zero initialized fields, never converged results
    forces_every::Int = 10
    diagnostics_every::Int = 100
    planes::Vector{Plane} = Plane[]
    volume_vtk::Bool = false
    surface_lbmp::Bool = true
    wall_samples::Bool = true         # local wall-cell/facet samples; static geometry + pressure frames
    surface_vtk::Bool = false
    averaging_start_ctu::Float64 = 0.0
    checkpoint_minutes::Float64 = 30.0
    checkpoint_keep::Int = 2
end

struct CaseConfig
    dir::String
    name::String
    stl_path::String
    stl_scale::Float64
    stl_sha::String
    config_sha::String
    precision::DataType
    flow::FlowSpec
    reference_chord::Float64
    reference_area::Float64
    reference_length::Float64
    moment_center::V3                 # chord-relative [from leading edge X, mid-span Y, mid-height Z]
    mesh::MeshSpec
    offset::V3
    numerics::Numerics
    walls::WallSpec
    sponge_thickness::Float64         # depth of the absorbing layers, as a fraction of the reference length
    sponge_strength::Float64
    mass_control::Bool
    outputs::OutputSpec
    build_only::Bool
    raw::Dict{String,Any}
end

_get(d, keys...; default=nothing) = begin
    cur = d
    for k in keys
        (cur isa AbstractDict && haskey(cur, k)) || return default
        cur = cur[k]
    end
    cur === nothing ? default : cur
end

# ---------------------------------------------------------------- reading the settings
# Nothing in a case file is passed over in silence: a name this solver does not know, a value of the wrong kind and a
# value outside its range all stop the run with the name of the setting.
"Names of the solver's own block; a pair is a block inside the block."
const OWN_SETTINGS = ["precision", "threads", "mass_control",
    "mesh" => ["levels", "finest_dx_m", "surface_level", "band_fine", "band", "seal_cavities", "periodic", "regions", "surface_levels",
               "wake" => ["length", "level_offset", "margin"]],
    "numerics" => ["hrr_sigma", "sgs", "c_wale", "c_smagorinsky", "u_lattice"],
    "walls" => ["wall_function" => ["enabled", "sampling", "filter_steps", "pressure_gradient"]],
    "boundaries" => ["inlet", "outlet", "y_min", "y_max", "z_min", "z_max"],
    "sponge" => ["strength"],
    "outputs" => ["surface_vtk", "surface_lbmp", "wall_samples", "max_plane_samples", "averaging_start_ctu"],
    "checkpoint" => ["every_minutes", "keep"]]
"Names this solver reads in the two blocks that all lattice solvers share."
const SHARED_SETTINGS = [
    "basic" => ["stl_file", "stl_scale", "alpha", "beta", "ground_up_axis", "reference_chord", "reference_length_for_meshing", "reference_area_of_full_model",
                "fluid" => ["density", "kinematic_viscosity", "speed_of_sound"], "flow" => ["velocity"],
                "simulation" => ["steps", "output_freq", "slice_output_freq", "output_startup_slices", "build_only"]],
    "advanced" => ["domain" => ["upstream", "downstream", "lateral", "height", "sponge_thickness", "preserve_symmetry_y", "span_override",
                                "object_center_x_m", "object_center_y_m", "object_center_z_m"],
                   "refinement" => ["symmetric_analysis"], "boundary" => ["periodic_y", "transverse_freestream", "z_walls"],
                   "diagnostics" => ["freq"], "forces" => ["moment_center", "output_freq"], "slice" => ["planes", "export_fields"]]]

"Names of earlier versions, with the values that still describe what the solver does; any other value is refused."
const FORMER_SETTINGS = Dict("octree_q19.enabled" => (true,), "octree_q19.pin_threads" => (false,), "octree_q19.walls.scheme" => ("bouzidi",),
    "octree_q19.numerics.collision" => ("hrr", "rr"), "octree_q19.numerics.temporal_interpolation" => ("linear",), "octree_q19.walls.wall_function.law" => ("reichardt",),
    "octree_q19.sponge.faces" => ("farfield",))

"Number of letters to add, drop or change to turn one name into another."
function _name_distance(a::AbstractString, b::AbstractString)
    x, y = collect(a), collect(b); row = collect(0:length(y))
    for i in eachindex(x)
        diagonal = row[1]; row[1] = i
        for j in eachindex(y)
            diagonal, row[j + 1] = row[j + 1], min(row[j + 1] + 1, row[j] + 1, diagonal + (x[i] != y[j]))
        end
    end
    row[end]
end

"""
Compare the names of a block with the known ones. In the solver's own block (`strict`) any other name is refused. In a
shared block it is added to `unread`, unless it is within two letters of a known name that the block does not hold:
that is taken for a misspelling and refused.
"""
function check_names!(unread::Vector{String}, block, known, path::String; strict::Bool)
    block === nothing && return unread
    names = [n isa Pair ? n.first : n for n in known]
    at_top = isempty(path)
    block isa AbstractDict || error("$path must be a block with one or more of the names $(join(names, ", ")), not $(repr(block))")
    for (key, value) in block
        name = string(key); full = at_top ? name : "$path.$name"; at = findfirst(==(name), names)
        if at !== nothing
            known[at] isa Pair && check_names!(unread, value, known[at].second, full; strict=strict)
        elseif haskey(FORMER_SETTINGS, full)
            allowed = FORMER_SETTINGS[full]
            value in allowed || error("$full: $(repr(value)) belongs to an earlier version of this solver; only $(join(repr.(allowed), " or ")) is still possible")
        else
            close = [n for n in names if !haskey(block, n) && length(n) > 4 && _name_distance(name, n) <= 2]
            (strict || !isempty(close)) && error("$full is not a setting of this solver. " *
                (isempty(close) ? "Known here: $(join(names, ", "))" : "Did you mean $(join(close, " or "))?"))
            push!(unread, full)
        end
    end
    unread
end
"Check every name of a parsed case file; returns the names of the shared blocks that this solver does not read."
function unread_settings(raw::AbstractDict)
    unread = String[]
    check_names!(unread, raw, ["octree_q19"; first.(SHARED_SETTINGS)], ""; strict=false)
    check_names!(unread, _get(raw, "octree_q19"), OWN_SETTINGS, "octree_q19"; strict=true)
    for (name, known) in SHARED_SETTINGS
        check_names!(unread, _get(raw, name), known, name; strict=false)
    end
    sort!(unread)
end

_refuse(keys, value, wanted) = error("$(join(keys, ".")) is $(repr(value)); it must be $wanted")
"A finite number of the case file within `lo` and `hi`, or above `above`."
function _number(raw, keys...; default, lo::Real=-Inf, hi::Real=Inf, above::Real=-Inf)
    v = _get(raw, keys...); v === nothing && return Float64(default)
    x = v isa Real && !(v isa Bool) ? Float64(v) : v isa AbstractString ? something(tryparse(Float64, strip(v)), NaN) : NaN
    wanted = "a number" * (above > -Inf ? " above $above" : lo > -Inf ? " of $lo or more" : "") * (hi < Inf ? " and at most $hi" : "")
    isfinite(x) && lo <= x <= hi && x > above || _refuse(keys, v, wanted)
    x
end
"A whole number of the case file within `lo` and `hi`."
function _whole(raw, keys...; default, lo::Int=typemin(Int), hi::Int=typemax(Int))
    v = _get(raw, keys...); v === nothing && return Int(default)
    v isa Real && !(v isa Bool) && isinteger(v) && lo <= v <= hi ||
        _refuse(keys, v, "a whole number" * (lo > typemin(Int) ? " of $lo or more" : "") * (hi < typemax(Int) ? " and at most $hi" : ""))
    Int(v)
end
"A switch of the case file: true or false, also as the words yes, no, on and off."
function _switch(raw, keys...; default::Bool)
    v = _get(raw, keys...); v === nothing && return default
    v isa Bool && return v
    word = v isa AbstractString ? lowercase(strip(v)) : ""
    word in ("true", "yes", "on") ? true : word in ("false", "no", "off") ? false : _refuse(keys, v, "true or false")
end
"One of several words of the case file."
function _choice(raw, keys...; default::Symbol, allowed)
    v = _get(raw, keys...); v === nothing && return default
    word = v isa AbstractString ? Symbol(lowercase(strip(v))) : Symbol("")
    word in allowed || _refuse(keys, v, "one of $(join(allowed, ", "))")
    word
end

"""
The body as it stands in the flow, before it is placed in the box: scaled, in a ground case turned from z-up to the
solver's y-up as src/geometry/geometry.jl does, (x, y, z) -> (x, z, -y), then turned by alpha (about y) and beta (about z)
about the centre of its box. Returns the triangles and the number of degenerate ones left out.
"""
function body_triangles(path::AbstractString, scale::Float64; z_up::Bool=false, alpha_deg::Float64=0.0, beta_deg::Float64=0.0)
    tri, dropped = read_stl(path)
    tri = [(vmul(t[1], scale), vmul(t[2], scale), vmul(t[3], scale)) for t in tri]
    z_up && (tri = [((t[1][1], t[1][3], -t[1][2]), (t[2][1], t[2][3], -t[2][2]), (t[3][1], t[3][3], -t[3][2])) for t in tri])
    if alpha_deg != 0 || beta_deg != 0
        lo, hi = bounds(tri); c = vmul(vadd(lo, hi), 0.5)
        turn(p) = vadd(rotate_alpha_beta(vsub(p, c), alpha_deg, beta_deg), c)
        tri = [(turn(t[1]), turn(t[2]), turn(t[3])) for t in tri]
    end
    tri, dropped
end

"Rotation of a point by alpha degrees about +y (positive alpha puts the nose up and the trailing edge down, in a flow along +x) then beta about +z, as src/geometry/geometry.jl."
@inline function rotate_alpha_beta(v::V3, alpha_deg::Float64, beta_deg::Float64)
    a = deg2rad(alpha_deg); b = deg2rad(beta_deg)
    ca, sa = cos(a), sin(a); cb, sb = cos(b), sin(b)
    x1 = ca * v[1] + sa * v[3]; y1 = v[2]; z1 = -sa * v[1] + ca * v[3]
    (cb * x1 - sb * y1, sb * x1 + cb * y1, z1)
end

"Whether the surface file of a ground case has z upward (the solver's ground is at y = 0, so y is up by default)."
ground_z_up(raw, ground::Bool) = ground && _choice(raw, "basic", "ground_up_axis"; default=:y, allowed=(:y, :z)) == :z

"""
Domain size and STL placement as the app's YAML means them: clearances `upstream`, `downstream`, `lateral` and
`height` in units of the reference length (the app writes them as `d / mesh_reference`), measured from the box
`lo`..`hi` of the body as it stands in the flow (`body_triangles`); the body's min x sits at `upstream` reference
lengths from the inlet; y and z are centred unless `object_center_{x,y,z}_m` are given. The domain is then rounded up
to an even number of coarse cells by the generator (the placement stays).
"""
function domain_and_offset(raw, lo::V3, hi::V3, reference_length::Float64, levels::Int, dx_finest::Float64; half_y::Bool=false,ground::Bool=false)
    room(name, default) = _number(raw, "advanced", "domain", name; default=default, lo=0) * reference_length
    up = room("upstream", 4.0); down = room("downstream", 8.0); lat = room("lateral", 4.0); hgt = room("height", 4.0)
    ext = vsub(hi, lo)
    preserve_y = _switch(raw, "advanced", "domain", "preserve_symmetry_y"; default=false)
    preserve_y && !half_y && error("preserve_symmetry_y requires a symmetry boundary")
    preserve_y && hi[2]<=0 && error("The preserved model lies entirely outside the positive-Y symmetry domain")
    dx1 = dx_finest * 2.0^(levels - 1)
    given(name; kw...) = _get(raw, "advanced", "domain", name) === nothing ? nothing : _number(raw, "advanced", "domain", name; default=0, kw...)
    span = given("span_override"; above=0)
    size_x = up + ext[1] + down
    # A staged full model straddles Y=0: retain its location and mesh only Y>=0.
    centered_symmetry=half_y && lo[2]<0<hi[2]
    size_y = span !== nothing ? span : half_y ? (preserve_y || centered_symmetry ? hi[2] : ext[2]) + lat : ground ? ext[2]+hgt : ext[2]+2lat
    size_z = ext[3] + 2*(ground ? lat : hgt)
    # round each axis up to an even number of coarse cells (the generator requires it; periodic axes must be exact)
    n = ntuple(a -> (v = (size_x, size_y, size_z)[a] / dx1; c = ceil(Int, v - 1e-9); c + c % 2), 3)
    domain = ntuple(a -> n[a] * dx1, 3)
    cx = given("object_center_x_m"); cy = given("object_center_y_m"); cz = given("object_center_z_m")
    half_y && cy !== nothing && error("advanced.domain.object_center_y_m cannot move a body off the y = 0 symmetry plane; omit it")
    centre = (cx === nothing ? up + ext[1] / 2 : cx,
              cy === nothing ? (preserve_y || centered_symmetry ? (lo[2]+hi[2])/2 : half_y||ground ? ext[2]/2 : domain[2]/2) : cy,
              cz === nothing ? domain[3] / 2 : cz)
    offset = vsub(centre, vmul(vadd(lo, hi), 0.5))
    domain, offset
end

"Write a deterministic typed representation, preserving array order and exact numeric values."
function _write_config_identity(io, value)
    if value isa AbstractDict
        print(io,'{')
        for key in sort!(collect(keys(value));by=string)
            print(io,repr(String(key)),':');_write_config_identity(io,value[key])
        end
        print(io,'}')
    elseif value isa AbstractVector
        print(io,'[');foreach(v->_write_config_identity(io,v),value);print(io,']')
    elseif value isa Bool
        print(io,value ? "true;" : "false;")
    elseif value isa Integer
        print(io,"number:",value,"/1;")
    elseif value isa AbstractFloat && isfinite(value)
        # 1 and 1.0 are the same setting; nearby representable floats remain
        # distinct. Exact rationals avoid rounding large integers or floats.
        rational=rationalize(BigInt,value;tol=zero(value))
        print(io,"number:",numerator(rational),'/',denominator(rational),';')
    elseif value isa AbstractString
        print(io,"string:",repr(value),';')
    elseif value===nothing
        print(io,"null;")
    else
        print(io,string(typeof(value)),':',repr(value),';')
    end
end

"""
Physical setup identity: the same for two case files that give the same flow on the same mesh. Left out are the
format, the length of the run, the steps of outputs and histories, the pictures, the checkpoints and the number of
threads. The start of the averages stays in, because a continued run carries its sums on; so does the step of the
diagnostics when the mass control, which acts at that step, is on.
"""
function _configuration_fingerprint(raw::AbstractDict)
    setup = deepcopy(raw)
    drop(keys, names) = (block = _get(setup, keys...); block isa AbstractDict && foreach(n -> delete!(block, n), names))
    drop(("basic", "simulation"), ("build_only", "steps", "output_freq", "slice_output_freq", "output_startup_slices"))
    drop(("advanced", "forces"), ("output_freq",))
    drop(("advanced",), ("slice",))
    _switch(raw, "octree_q19", "mass_control"; default=false) || drop(("advanced",), ("diagnostics",))
    drop(("octree_q19",), ("threads", "checkpoint"))
    drop(("octree_q19", "outputs"), ("surface_vtk", "surface_lbmp", "wall_samples", "max_plane_samples"))
    for keys in (("basic", "simulation"), ("advanced", "forces"), ("octree_q19", "outputs"))     # an emptied block is the same as none
        block = _get(setup, keys...); block isa AbstractDict && isempty(block) && delete!(_get(setup, keys[1]), keys[2])
    end
    bytes2hex(sha256(sprint(io->_write_config_identity(io,setup))))
end

"""
The conditions on the six outer faces and the axes on which the box is joined to itself. A setting for one face goes
before one for several (`transverse_freestream`); two settings that say different things of the same face are refused.
"""
function outer_faces(raw, half_y::Bool, ground::Bool)
    clash(a, b) = error("the case file contradicts itself: $a, but $b; take one of the two out")
    side = _switch(raw, "advanced", "boundary", "transverse_freestream"; default=false) ? :freestream : :slip
    faces = [:inlet, :outlet, half_y ? :symmetry : ground ? :ground : side, side, side, side]
    wall = _choice(raw, "advanced", "boundary", "z_walls"; default=:none, allowed=(:slip, :noslip))
    wall == :none || (faces[5] = faces[6] = wall)
    given = fill(false, 6); names = ("inlet", "outlet", "y_min", "y_max", "z_min", "z_max")
    for (i, name) in enumerate(names)
        _get(raw, "octree_q19", "boundaries", name) === nothing && continue
        given[i] = true
        faces[i] = _choice(raw, "octree_q19", "boundaries", name; default=:slip, allowed=(:inlet, :outlet, :slip, :freestream, :noslip, :symmetry, :ground, :periodic))
        faces[i] in (:symmetry, :ground) && i != 3 && error("octree_q19.boundaries.$name cannot be $(faces[i]): " *
            (faces[i] == :symmetry ? "symmetry means a half model, whose loads are doubled, and is possible at y_min only; a mirror without that is called slip" :
                                     "the ground is at y_min only; a standing wall elsewhere is called noslip"))
        i > 4 && wall != :none && faces[i] != wall && clash("advanced.boundary.z_walls is $wall", "octree_q19.boundaries.$name is $(faces[i])")
    end
    model = _get(raw, "advanced", "refinement", "symmetric_analysis")
    given[3] && model !== nothing && (faces[3] == :symmetry, faces[3] == :ground) != (half_y, ground) &&
        clash("advanced.refinement.symmetric_analysis is $model", "octree_q19.boundaries.y_min is $(faces[3])")
    joined = _get(raw, "octree_q19", "mesh", "periodic")
    joined === nothing || (joined isa AbstractVector && length(joined) == 3 && all(x -> x isa Bool, joined)) ||
        _refuse(("octree_q19", "mesh", "periodic"), joined, "a list of three times true or false, for x, y and z")
    periodic = joined === nothing ? [false, _switch(raw, "advanced", "boundary", "periodic_y"; default=false), false] : Bool.(joined)
    both = _get(raw, "advanced", "boundary", "periodic_y")
    both !== nothing && joined !== nothing && _switch(raw, "advanced", "boundary", "periodic_y"; default=false) != periodic[2] &&
        clash("advanced.boundary.periodic_y is $both", "octree_q19.mesh.periodic gives $(periodic[2]) for y")
    for a in 1:3
        pair = (2a - 1, 2a); asked = [faces[i] == :periodic for i in pair]
        all(asked) && (periodic[a] = true)
        if periodic[a]
            for i in pair
                faces[i] in (:symmetry, :ground) && error("the box cannot be periodic in $("xyz"[a]) and have the condition $(faces[i]) at $(names[i])")
                given[i] && faces[i] != :periodic && error("octree_q19.boundaries.$(names[i]) is $(faces[i]), but the box is periodic in $("xyz"[a])")
                a == 3 && wall != :none && clash("advanced.boundary.z_walls is $wall", "the box is periodic in z")
                faces[i] = :periodic
            end
        elseif any(asked)
            error("octree_q19.boundaries: $(names[pair[1]]) and $(names[pair[2]]) must both be periodic or neither")
        end
    end
    Tuple(faces), Tuple(periodic)
end

"Corner points and sizes of a refinement region; the names of its block are checked."
function refinement_region(r, i::Int, levels::Int)
    at = "octree_q19.mesh.regions[$i]"
    r isa AbstractDict || error("$at must be a block with the name type")
    shapes = (box=["min", "max"], sphere=["center", "radius"], cylinder=["from", "to", "radius"])
    kind = _choice(r, "type"; default=:box, allowed=keys(shapes))
    check_names!(String[], r, vcat(["type", "level"], shapes[kind]), at; strict=true)
    foreach(n -> haskey(r, n) || error("$at: $n is missing"), shapes[kind])
    point(n) = (v = r[n]; v isa AbstractVector && length(v) == 3 && all(x -> x isa Real && !(x isa Bool), v) ? Tuple(Float64.(v)) : error("$at.$n must be a list of three numbers"))
    level = _whole(r, "level"; default=levels, lo=1, hi=levels)
    if kind == :box
        lo, hi = point("min"), point("max"); all(lo .< hi) || error("$at: every number of min must be below that of max")
        return Region(:box, level; lo=lo, hi=hi)
    end
    radius = _number(r, "radius"; default=0, above=0)
    kind == :sphere ? Region(:sphere, level; centre=point("center"), radius=radius) : Region(:cylinder, level; lo=point("from"), hi=point("to"), radius=radius)
end

"The planes of the field pictures: a name (xz_mid, xy_mid, yz_mid) or a block such as {plane: xz, y: 0.5}."
function field_planes(raw, domain)
    planes = Plane[]; axes = Dict("yz" => :x, "xz" => :y, "xy" => :z); number = Dict(:x => 1, :y => 2, :z => 3)
    asked = _get(raw, "advanced", "slice", "planes"; default=Any[])
    asked isa AbstractVector || _refuse(("advanced", "slice", "planes"), asked, "a list")
    for p in asked
        name = lowercase(String(p isa AbstractDict ? something(get(p, "plane", nothing), "") : p))
        axis = get(axes, p isa AbstractDict ? name : replace(name, r"_mid$" => ""), nothing)
        (axis !== nothing && (p isa AbstractDict || endswith(name, "_mid"))) || error("advanced.slice.planes: unknown plane $(repr(p)); known are xz_mid, xy_mid, yz_mid and blocks such as {plane: xz, y: 0.5}")
        if p isa AbstractDict
            get(p, String(axis), nothing) === nothing && error("advanced.slice.planes: the plane $name needs its place, $axis")
            check_names!(String[], p, ["plane", String(axis)], "advanced.slice.planes"; strict=true)
            pos = _number(p, String(axis); default=0); far = domain[number[axis]]
            -1e-8 <= pos <= far + 1e-8 || error("advanced.slice.planes: the plane $name at $axis = $pos m is outside the box, which goes from 0 to $far m")
            pos = clamp(pos, 0, far)                 # a place on the face, rounded up in its last digit
            push!(planes, Plane(axis, pos, "$(name)_$(replace(@sprintf("%.6g", pos), "." => "p"))"))
        else
            push!(planes, Plane(axis, domain[number[axis]] / 2, name))
        end
    end
    planes
end

"Load `config.yaml` of a case directory into a CaseConfig; the STL is read for its bounds and hash."
function load_case(dir::AbstractString; build_only::Union{Nothing,Bool}=nothing)
    path = joinpath(dir, "config.yaml")
    isfile(path) || error("no config.yaml in $dir")
    # String(::Vector{UInt8}) may take ownership and empty its input. Keep the
    # immutable text so parsing cannot erase the bytes used by the fingerprint.
    text = read(path, String)
    raw = YAML.load(text; dicttype=Dict{String,Any})
    raw isa AbstractDict || error("$path holds no settings")
    unread = unread_settings(raw)
    isempty(unread) || println("[Settings] in the case file but not read by this solver: ", join(unread, ", "))
    # The app can emit 1 versus 1.0 after a JSON round trip. Fingerprint parsed
    # values so equivalent build/run inputs reuse the same mesh and checkpoint.
    config_sha = _configuration_fingerprint(raw)
    q = _get(raw, "octree_q19"; default=Dict{String,Any}())
    stl = _get(raw, "basic", "stl_file")
    stl isa AbstractVector && length(stl) > 1 && error("basic.stl_file names $(length(stl)) files; this solver takes one surface file, so put all bodies into it")
    stl isa AbstractVector && (stl = isempty(stl) ? nothing : first(stl))
    stl === nothing && error("basic.stl_file is required")
    stl_path = isabspath(String(stl)) ? String(stl) : joinpath(dir, String(stl))
    isfile(stl_path) || error("STL not found: $stl_path")
    stl_scale = _number(raw, "basic", "stl_scale"; default=1, above=0)
    sym = _get(raw, "advanced", "refinement", "symmetric_analysis")
    ground = sym isa AbstractString && lowercase(strip(sym)) == "ground"
    half_y = !ground && try _switch(raw, "advanced", "refinement", "symmetric_analysis"; default=false)
        catch; _refuse(("advanced", "refinement", "symmetric_analysis"), sym, "true (half model), false or ground") end
    faces, periodic = outer_faces(raw, half_y, ground)
    half_y = faces[3] == :symmetry; ground = faces[3] == :ground
    flow = FlowSpec(density=_number(raw, "basic", "fluid", "density"; default=1.225, above=0), nu=_number(raw, "basic", "fluid", "kinematic_viscosity"; default=1.5e-5, above=0),
                    sound=_number(raw, "basic", "fluid", "speed_of_sound"; default=343, above=0), velocity=_number(raw, "basic", "flow", "velocity"; default=30, above=0),
                    alpha_deg=_number(raw, "basic", "alpha"; default=0), beta_deg=_number(raw, "basic", "beta"; default=0))
    half_y && flow.beta_deg != 0 && error("basic.beta must be 0 with a symmetry plane: in sideslip the two halves of the flow differ")
    ground && (flow.alpha_deg != 0 || flow.beta_deg != 0) && error("basic.alpha and basic.beta must be 0 in a ground case: they turn the body about the solver's y and z, which are not its pitch and yaw axes when y is up. Turn the surface file instead")
    z_up = ground_z_up(raw, ground)
    plain = body_triangles(stl_path, stl_scale; z_up=z_up)[1]
    lo, hi = bounds(plain)          # the references follow the body as drawn, the box the body as it stands in the flow
    tlo, thi = flow.alpha_deg == 0 && flow.beta_deg == 0 ? (lo, hi) : bounds(body_triangles(stl_path, stl_scale; z_up=z_up, alpha_deg=flow.alpha_deg, beta_deg=flow.beta_deg)[1])
    ref_len = _number(raw, "basic", "reference_length_for_meshing"; default=hi[1] - lo[1], above=0)
    levels = _whole(q, "mesh", "levels"; default=4, lo=1, hi=12)
    _get(q, "mesh", "finest_dx_m") === nothing && error("octree_q19.mesh.finest_dx_m is required")
    dx_finest = _number(raw, "octree_q19", "mesh", "finest_dx_m"; default=0, above=0)
    domain, offset = domain_and_offset(raw, tlo, thi, ref_len, levels, dx_finest; half_y=half_y, ground=ground)
    m(name...) = ("octree_q19", "mesh", name...)
    regions = Region[refinement_region(r, i, levels) for (i, r) in enumerate(_get(q, "mesh", "regions"; default=Any[]))]
    surface_levels = map(enumerate(_get(q, "mesh", "surface_levels"; default=Any[]))) do (i, s)
        at = "octree_q19.mesh.surface_levels[$i]"
        check_names!(String[], s, ["level", "box" => ["min", "max"]], at; strict=true)
        box(n) = (v = _get(s, "box", n); v isa AbstractVector && length(v) == 3 ? Tuple(Float64.(v)) : error("$at.box.$n must be a list of three numbers"))
        all(box("min") .< box("max")) || error("$at.box: every number of min must be below that of max")
        SurfaceLevel(_whole(s, "level"; default=levels, lo=1, hi=levels), box("min"), box("max"))
    end
    for (i, r) in enumerate(regions)
        grow(d) = (d, d, d); lo, hi = r.kind == :box ? (r.lo, r.hi) : r.kind == :sphere ? (r.centre .- grow(r.radius), r.centre .+ grow(r.radius)) : (min.(r.lo, r.hi) .- grow(r.radius), max.(r.lo, r.hi) .+ grow(r.radius))
        all(hi .> 0) && all(lo .< domain) || error("octree_q19.mesh.regions[$i] lies outside the box, which goes from 0 to $(join(round.(domain; sigdigits=6), ", ")) m")
    end
    mesh = MeshSpec(domain=domain, periodic=periodic, levels=levels, dx_finest=dx_finest,
                    surface_level=_whole(raw, m("surface_level")...; default=levels, lo=1, hi=levels),
                    band_fine=_whole(raw, m("band_fine")...; default=8, lo=3), band=_whole(raw, m("band")...; default=6, lo=3),
                    wake_length=_number(raw, m("wake", "length")...; default=any(faces .== :inlet) ? 1.0 : 0.0, lo=0),
                    wake_level_offset=_whole(raw, m("wake", "level_offset")...; default=1, lo=0), wake_margin=_number(raw, m("wake", "margin")...; default=0.1, lo=0),
                    regions=regions, surface_levels=collect(SurfaceLevel, surface_levels), faces=faces,
                    seal_cavities=_switch(raw, m("seal_cavities")...; default=false))
    n(name) = ("octree_q19", "numerics", name)
    plain_collision = _get(raw, n("collision")...) == "rr"           # a name of earlier versions: the collision without velocity slopes
    sigma = _number(raw, n("hrr_sigma")...; default=plain_collision ? 1 : 0.98, lo=0.5, hi=1)
    plain_collision && sigma != 1 && error("octree_q19.numerics: collision rr, a name of an earlier version, means hrr_sigma 1, but hrr_sigma is $sigma; take one of the two out")
    plain_collision && println("[Settings] octree_q19.numerics.collision: rr, a name of an earlier version, is read as hrr_sigma: 1")
    numerics = Numerics(hrr_sigma=sigma,
                        sgs=_choice(raw, n("sgs")...; default=:wale, allowed=(:wale, :smagorinsky, :vreman, :none)),
                        c_wale=_number(raw, n("c_wale")...; default=0.5, lo=0), c_smagorinsky=_number(raw, n("c_smagorinsky")...; default=0.1, lo=0),
                        u_lattice=_number(raw, n("u_lattice")...; default=0.08, above=0, hi=0.12))
    w(name) = ("octree_q19", "walls", "wall_function", name)
    walls = WallSpec(wall_function=_switch(raw, w("enabled")...; default=false), sampling=_choice(raw, w("sampling")...; default=:normal_1, allowed=(:cell, :normal_1, :normal_2)),
                     filter_steps=_whole(raw, w("filter_steps")...; default=50, lo=1), pressure_gradient=_switch(raw, w("pressure_gradient")...; default=false))
    chord = _number(raw, "basic", "reference_chord"; default=ref_len, above=0)
    # the loads of a half model are doubled, so an area left out is that of both halves: twice the part of the body on its side of the plane y = 0 (a drawing can pass the plane by rounding)
    width = half_y ? 2 * max(hi[2] - max(lo[2], 0), min(hi[2], 0) - lo[2]) : hi[2] - lo[2]
    s(name) = ("basic", "simulation", name); out(name) = ("octree_q19", "outputs", name)
    steps = _whole(raw, s("steps")...; default=1000, lo=0)
    volume_every = _whole(raw, s("output_freq")...; default=steps + 1, lo=1)
    written = ["density", "pressure", "u", "v", "w", "velocity_magnitude", "vorticity"]; fields = _get(raw, "advanced", "slice", "export_fields"; default=written)
    fields isa AbstractVector && Set(fields) == Set(written) || println("[Settings] advanced.slice.export_fields has no effect here: the field pictures always hold $(join(written, ", "))")
    outputs = OutputSpec(steps=steps, output_every=volume_every, slice_every=_whole(raw, s("slice_output_freq")...; default=max(1, steps ÷ 10), lo=1),
                         startup_slices=_switch(raw, s("output_startup_slices")...; default=false),
                         forces_every=_whole(raw, "advanced", "forces", "output_freq"; default=10, lo=1), diagnostics_every=_whole(raw, "advanced", "diagnostics", "freq"; default=100, lo=1),
                         planes=field_planes(raw, domain), volume_vtk=volume_every <= steps,
                         surface_lbmp=_switch(raw, out("surface_lbmp")...; default=true), wall_samples=_switch(raw, out("wall_samples")...; default=true),
                         surface_vtk=_switch(raw, out("surface_vtk")...; default=false),
                         # the loads are not usable before the wind has crossed the box once
                         averaging_start_ctu=_number(raw, out("averaging_start_ctu")...; default=domain[1] / chord, lo=0),
                         checkpoint_minutes=_number(raw, "octree_q19", "checkpoint", "every_minutes"; default=30, lo=0), checkpoint_keep=_whole(raw, "octree_q19", "checkpoint", "keep"; default=2, lo=1))
    mc = _get(raw, "advanced", "forces", "moment_center")
    mc === nothing || (mc isa AbstractVector && length(mc) == 3 && all(x -> x isa Real && !(x isa Bool), mc)) || _refuse(("advanced", "forces", "moment_center"), mc, "a list of three numbers, in chords")
    moment = mc === nothing ? (0.25, 0.0, 0.0) : Tuple(Float64.(mc))
    single = (:f32, :single, :float32); double = (:f64, :double, :float64)
    precision = _choice(raw, "octree_q19", "precision"; default=:f32, allowed=(single..., double...)) in double ? Float64 : Float32
    _whole(raw, "octree_q19", "threads"; default=0, lo=0)      # read by Aero Lab, which starts the solver with that many; 0 = its own choice
    plane_sample_limit(raw)
    bo = build_only === nothing ? _switch(raw, s("build_only")...; default=false) : build_only
    CaseConfig(String(dir), basename(normpath(dir)), stl_path, stl_scale, bytes2hex(sha256(read(stl_path))), config_sha,
               precision, flow, chord, _number(raw, "basic", "reference_area_of_full_model"; default=width * (hi[3] - lo[3]), above=0), ref_len, moment,
               mesh, offset, numerics, walls,
               _number(raw, "advanced", "domain", "sponge_thickness"; default=0.2, lo=0), _number(raw, "octree_q19", "sponge", "strength"; default=0.05, lo=0, hi=1),
               _switch(raw, "octree_q19", "mass_control"; default=false), outputs, bo, raw)
end

"""
A configuration for tests and synthetic cases: the mesh spec, a lattice viscosity of the finest level (physical
values are derived so that `lattice_scaling` returns it), numerics and walls.
"""
function test_case_config(spec::MeshSpec; nu_lattice::Float64=0.01, u_lattice::Float64=0.08, velocity::Float64=1.0, hrr_sigma::Float64=1.0,
                          sgs::Symbol=:none, walls::WallSpec=WallSpec(), steps::Int=100, precision::DataType=Float32, name::String="test",
                          body_force::NTuple{3,Float64}=(0.0, 0.0, 0.0))
    nu_phys = nu_lattice * velocity * spec.dx_finest / u_lattice
    scratch=joinpath(get(ENV,"LUDWIG_PRIVATE_ROOT",normpath(joinpath(@__DIR__,"..","..","..","..","02_PRIVATE_PROJECT_DEVELOPMENT"))),"TEMP_DELETEABLE","q19_tests");mkpath(scratch)
    CaseConfig(mktempdir(scratch), name, "", 1.0, "", "", precision,
               FlowSpec(nu=nu_phys, velocity=velocity), spec.domain[1], spec.domain[2] * spec.domain[3], spec.domain[1], (0.0, 0.0, 0.0),
               spec, (0.0, 0.0, 0.0), Numerics(hrr_sigma=hrr_sigma, sgs=sgs, u_lattice=u_lattice, body_force=body_force), walls, 0.0, 0.0, false,
               OutputSpec(steps=steps), false, Dict{String,Any}())
end

"Lattice scaling of the finest level: dt, velocity scale, viscosity and tau per level."
struct LatticeScaling
    u_lattice::Float64
    velocity_scale::Float64           # m/s per lattice unit of velocity
    dt_finest::Float64                # s
    dx_finest::Float64
    nu_lattice::Vector{Float64}       # per level, lattice units of that level
    tau::Vector{Float64}
    reynolds::Float64
    mach_lattice::Float64
end
function lattice_scaling(cfg::CaseConfig)
    u = cfg.numerics.u_lattice; U = cfg.flow.velocity
    vs = U / u; dxf = cfg.mesh.dx_finest; dtf = dxf / vs
    L = cfg.mesh.levels
    nul = [cfg.flow.nu * (dtf * 2.0^(L - l)) / (dxf * 2.0^(L - l))^2 for l in 1:L]
    tau = [3nu + 0.5 for nu in nul]
    LatticeScaling(u, vs, dtf, dxf, nul, tau, U * cfg.reference_chord / cfg.flow.nu, u * sqrt(3))
end
