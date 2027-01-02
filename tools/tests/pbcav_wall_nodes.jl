# Every wall node of the low-speed meshes lies on the section's curve, to 1e-10 chord (rule G1 of the mesh standard), and that curve on the section's formula.
#   julia --startup-file=no --project=third_party/JXfoil tools/tests/pbcav_wall_nodes.jl
# The meshes come by Airfoil Lab's own route: the page's case, the section's file, the knobs, the mesh maker, its refinement. No flow is computed.
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
push!(LOAD_PATH, joinpath(ROOT, "solvers", "pbcav_s1030", "src", "pbcav"))      # the solver's packages beside the app's
using Test, Printf, KernelAbstractions
ENV["LUDWIG_PRIVATE_ROOT"] = mktempdir()
include(joinpath(ROOT, "solvers", "pbcav_s1030", "src", "pbcav", "PBCav.jl")); const P = PBCav; const E = P.ElementMesh
include(joinpath(ROOT, "apps", "airfoil_web", "src", "server.jl")); const A = AirfoilWeb; const B = A.CFDBackend; const N = A.AirfoilNurbs
const LIMIT = 1e-10

"The mesh that the app builds for a section: its blocks, the file that the mesh maker read, the knobs and the call."
function app_mesh(foil, resolution; aligned=false, flow...)
    dir = mktempdir(); solver = joinpath(ROOT, "solvers", "pbcav_s1030"); path = joinpath(dir, "airfoil.dat")
    asked = merge(Dict{String,Any}("reynolds"=>3e6, "alpha_deg"=>2.0, "lowspeed_resolution"=>resolution), Dict{String,Any}(string(k)=>v for (k, v) in flow),
        aligned ? Dict{String,Any}("cfd_streamline_align"=>true, "cfd_streamline_admission"=>"strict") : Dict{String,Any}())
    case = A._validated_case(Dict("airfoil"=>foil, "backends"=>["lowspeed"], "flow"=>asked)); section = case["airfoil"]
    A._save_geometry(A.AirfoilJXBackend.resolve_airfoil(section).airfoil, path)
    resolved = B._lowspeed_resolve_flow(section, path, case["flow"]); ls = B.lowspeed_configuration(resolved)
    extra = nothing
    knobs = if resolved["lowspeed_topology"] == "ch_native"
        file, geometry, gap = B._lowspeed_ch_geometry(case, path, dir, resolved); extra = get(geometry, "gurney", nothing)
        merge(B._lowspeed_ch_knobs(ls, gap), Dict("PB_FOIL"=>file))
    else
        file, _ = B._lowspeed_geometry(case, path, dir, solver); i = B._lowspeed_input(solver, "-", file, ls, 2.0, dir; mesh_only=true)
        merge(Dict("PB_MESH"=>i["mesh"], "PB_MESH_LE_DS"=>string(i["le_ds"]), "PB_MESH_TE_BASE"=>"0", "PB_FOIL"=>String(file)), Dict(k=>string(v) for (k, v) in i["knobs"]))
    end
    k, src = P.read_knobs(merge(Dict{String,String}(knobs), Dict("PB_DOMAIN"=>"freeair", "PB_ALPHA"=>"2", "PB_RE"=>"3e6"))); call = P.mesh_call(k, src)
    b = P.cblocks(P.generate_v1(call); label="test"); r = P.remap_spec(k); r === nothing || (b = P.remap_columns(b, r).blocks)
    aligned && (b = along_streamlines(b, B.streamline_worker_cfg(section, resolved, 2.0, dir; gurney=extra)))
    b, _ = P.apply_baffle(P.freeair_blocks(P.refine_blocks(b, k, call)), k)
    (; b, file=String(file), k, call, topology=resolved["lowspeed_topology"])
end
"The blocks with their lines drawn along the panel method's streamlines, as lowspeed_ch_worker.jl does it (an option of the page)."
function along_streamlines(b, S)
    isdefined(Main, :MeshStreamlineMorph) || Base.include(Main, String(S["morph_module"])); isdefined(Main, :CMeshQualityMetrics) || Base.include(Main, String(S["quality_module"]))
    Base.invokelatest() do
        m, q = getfield(Main, :MeshStreamlineMorph), getfield(Main, :CMeshQualityMetrics)
        gates(X, Y, Xs, Ys) = Dict{String,Any}("gates"=>[Dict{String,Any}("gate"=>g[1], "value"=>g[3], "limit"=>g[4], "pass"=>g[5]) for g in
            q.quality_gates(q.quality_summary(X, Y, b.NIW, b.NIF; strip=(X=Xs, Y=Ys)); cavitating=false, strip_grade=true)])
        X, Y, Xs, Ys, _ = m.admit_morph(b.X, b.Y, b.NIW, b.NIF, b.Xs, b.Ys, m.read_streamline_paths(S["paths"]; expected=S["paths_sha256"]); quality=gates, params=m.params_from(S["params"]), rule=:strict)
        @test maximum(hypot.(X .- b.X, Y .- b.Y)) > 1e-4                         # the lines did move
        P.CBlocks("aligned", b.NI, b.NJ, b.NIW, b.NIF, X, Y, b.kind, b.NIs, b.NS, Xs, Ys, b.level, b.hashes)
    end
end
wall(b) = (w = b.NIW+1:b.NIW+b.NIF+1; (b.X[w, 1], b.Y[w, 1]))

"Largest distance of the nodes from the mesh maker's curve, followed along it from node to node."
function off_curve(x, y, c)
    s = off = 0.0
    for i in eachindex(x)
        s, d = P.nearest_arc(c, x[i], y[i], i == 1 ? 0.0 : s + hypot(x[i] - x[i-1], y[i] - y[i-1]), s); off = max(off, d)
    end
    off
end
"Smallest value of f between a and b: the best of 21 points, then golden sections around it, down to 1e-13 chord."
function smallest(f, a, b)
    g = range(a, b; length=21); j = argmin(f.(g)); lo, hi = g[max(j - 1, 1)], g[min(j + 1, 21)]
    for _ in 1:50
        u, v = lo + 0.381966(hi - lo), lo + 0.618034(hi - lo); f(u) < f(v) ? (hi = v) : (lo = u)
    end
    (lo + hi)/2
end
"Largest distance from an element's outline."
function off_outline(x, y, o)
    s = off = 0.0; L = o.s[end]
    for i in eachindex(x)
        g = i == 1 ? 0.0 : s + hypot(x[i] - x[i-1], y[i] - y[i-1]); f(q) = (r = E.at(o, q); hypot(r[1] - x[i], r[2] - y[i]))
        s = smallest(f, max(g - 0.002, 0.0), min(g + 0.002, L)); off = max(off, f(s))
    end
    off
end
"Largest distance from a section drawn in the app, as its definition gives it (the file between holds points of it)."
function off_drawn(x, y, S)
    us = range(S.U[1], S.U[end]; length=2001); q = [N.curve_point(S, u) for u in us]; off = 0.0
    for i in eachindex(x)
        f(u) = (r = N.curve_point(S, u); hypot(r[1] - x[i], r[2] - y[i])); j = argmin([hypot(r[1] - x[i], r[2] - y[i]) for r in q])
        off = max(off, f(smallest(f, us[max(j - 1, 1)], us[min(j + 1, 2001)])))
    end
    off
end

"Largest distance from the formula. Without it the curve would be judged only by the function that made the mesh."
function off_formula(x, y, at)
    off = 0.0
    for i in eachindex(x)
        u = sqrt(clamp(x[i], 0, 1)); d(side) = (f(v) = (r = at(v^2, side); hypot(r[1] - x[i], r[2] - y[i])); f(smallest(f, max(u - 0.1, 0.0), min(u + 0.1, 1.0))))
        off = max(off, min(d(1), d(-1)))
    end
    off
end
"The nodes of a thick edge lie on the straight line between its corners, and the corners on the wall's ends."
function off_base(b)
    b.NS == 0 && return 0.0
    x, y = b.Xs[1, :], b.Ys[1, :]; u, v = wall(b); t = (x[end] - x[1], y[end] - y[1]); n = hypot(t...)
    max(maximum(abs.((x .- x[1]) .* t[2] .- (y .- y[1]) .* t[1])) / n, minimum(hypot(x[1] - u[k], y[1] - v[k]) for k in (1, length(u))), minimum(hypot(x[end] - u[k], y[end] - v[k]) for k in (1, length(u))))
end

naca(id) = Dict{String,Any}("kind"=>"naca4", "id"=>id)
turned(foil, angle) = merge(foil, Dict("control"=>Dict{String,Any}("hinge"=>0.75, "angle_deg"=>angle)))
"The point of a NACA four-digit section at station q of the camber line, side 1 above and -1 below, from its formula; `last` closes the edge (0.1036) or leaves it open (0.1015)."
function formula(id, last)
    m, p, t = parse(Int, id[1:1])/100, parse(Int, id[2:2])/10, parse(Int, id[3:4])/100
    camber(q) = m == 0 ? 0.0 : q < p ? m/p^2*(2p*q - q^2) : m/(1 - p)^2*(1 - 2p + 2p*q - q^2)
    slope(q) = m == 0 ? 0.0 : q < p ? 2m/p^2*(p - q) : 2m/(1 - p)^2*(p - q)
    half(q) = q == 1 && last == 0.1036 ? 0.0 : 5t*(0.2969sqrt(q) - 0.1260q - 0.3516q^2 + 0.2843q^3 - last*q^4)
    (q, side) -> (a = atan(slope(q)); (q - side*half(q)*sin(a), camber(q) + side*half(q)*cos(a)))
end
"The section's outline by its formula, upper edge first, 2n + 1 points."
function outline(id; n=200, last=0.1036)
    at = formula(id, last); x = [(1 - cospi(k/n))/2 for k in 0:n]
    pts = vcat([at(q, 1) for q in reverse(x)], [at(q, -1) for q in x[2:end]]); first.(pts), Base.last.(pts)
end
closed(id) = ((x, y) = outline(id); Dict{String,Any}("kind"=>"dat", "id"=>"closed$id.dat", "coordinates"=>Dict("name"=>"closed$id", "x"=>x, "y"=>y)))

const CASES = (("closed edge, 0012", closed("0012"), "sharp", (;)), ("closed edge, 4415", closed("4415"), "sharp", (;)),
    ("thick edge, 0012", naca("0012"), "ch_native", (;)), ("thick edge, 4415", naca("4415"), "ch_native", (;)),
    ("control down, closed edge", turned(closed("2412"), 20.0), "sharp", (;)), ("control down, thick edge", turned(naca("2412"), 20.0), "ch_native", (;)),
    ("control up, thick edge", turned(naca("2412"), -15.0), "ch_native", (;)), ("Gurney flap", naca("2412"), "ch_native", (gurney_height=0.01, gurney_mode="lower")),
    ("lines along streamlines", naca("4412"), "ch_native", (aligned=true,)))

@testset "the app accepts its solver" begin
    @test B._lowspeed_snapshot_check() isa Tuple                             # the meshes below go round this check of the solver files
end

@testset "wall nodes on the section" begin
@testset "Airfoil Lab, $res: $name" for res in ("standard", "fine"), (name, foil, topology, flow) in CASES
    q = app_mesh(foil, res; flow...); x, y = wall(q.b); off = off_curve(x, y, P.section_curve(q.file))
    @printf("%-9s %-27s %5d wall nodes, off the curve by at most %.1e chord\n", res, name, length(x), off)
    @test q.topology == topology && off_base(q.b) <= LIMIT
    if !haskey(foil, "control")                                              # a closed edge comes from a file of 401 points, the others from 4,097
        id = match(r"\d{4}", foil["id"]).match; d = off_formula(x, y, formula(id, topology == "sharp" ? 0.1036 : 0.1015))
        @printf("%-9s %-27s off the formula by at most %.1e chord\n", "", "", d); @test d <= (topology == "sharp" ? 1e-6 : 1e-7)
    end
    @test off <= LIMIT
    @test q.k["PB_MESH_LEVEL"] == 0 || q.k["PB_MESH_REFINE"] === :curve      # the app never refines by midpoints
    @test haskey(foil, "control") == (q.k["PB_MESH_HINGE"] !== nothing)    # the hinge has its cells
end

@testset "a section drawn in the app" begin
    x, y = outline("2412"; last=0.1015); S = first(N.normalised(first(N.fit_outline(x, y; degree=4, ncp=15)))); q = app_mesh(A._nurbs_airfoil(S), "standard")
    x, y = wall(q.b); off, drawn = off_curve(x, y, P.section_curve(q.file)), off_drawn(x, y, S)
    @printf("drawn section: %d wall nodes, off the curve by at most %.1e chord, off the drawn definition by at most %.1e chord\n", length(x), off, drawn)
    @test off <= LIMIT
    @test drawn <= 1e-6                                                      # the file's 401 points and the curve between them
end

@testset "several elements" begin
    part(m, p, t, c; n=60) = (x = [(1 - cospi(k/n))/2 for k in 0:n]; h = [5t*(0.2969sqrt(s) - 0.1260s - 0.3516s^2 + 0.2843s^3 - 0.1015s^4) for s in x];
        z = [m == 0 ? 0.0 : s < p ? m/p^2*(2p*s - s^2) : m/(1 - p)^2*(1 - 2p + 2p*s - s^2) for s in x]; P.element_outline(c .* [reverse(x); x[2:end]], c .* [reverse(z .- h); (z .+ h)[2:end]]; tol=2e-5))
    main, flap, slat = part(0.02, 0.4, 0.12, 1.0), part(0.0, 0.4, 0.12, 0.3), part(0.08, 0.4, 0.12, 0.15)
    two = [main, P.in_slot(flap, P.trailing_edge(main), 30.0, 0.02, 0.01)]; three = [P.ahead_of(slat, main, 25.0, 0.015, 0.01); two]
    for (name, outlines) in (("main and flap", two), ("slat, main and flap", three)), fine in (1, 2), (k, b) in enumerate(E.element_blocks(outlines; fine))
        w = b.nw+1:size(b.X, 1)-b.nw; off = off_outline(b.X[w, 1], b.Y[w, 1], outlines[k])
        @printf("%-20s fine=%d, part %d: %4d wall nodes, off the outline by at most %.1e chord\n", name, fine, k, length(w), off)
        @test off <= LIMIT
    end
end

@testset "what the check sees" begin
    q = app_mesh(naca("2412"), "standard"); c = P.section_curve(q.file); x, y = wall(q.b); i = length(x) ÷ 3
    t = (x[i+1] - x[i-1], y[i+1] - y[i-1]); moved = copy(y); moved[i] += 1e-9*t[1]/hypot(t...); across = copy(x); across[i] -= 1e-9*t[2]/hypot(t...)
    @test 0.9e-9 < off_curve(across, moved, c) < 1.1e-9                      # one node moved by 1e-9 chord
    k = merge(q.k, Dict{String,Any}("PB_MESH_REFINE"=>:midpoint)); b = P.remap_columns(P.cblocks(P.generate_v1(q.call); label="test"), P.remap_spec(k)).blocks
    @test 6e-5 < off_curve(wall(P.refine_blocks(b, k, q.call))..., c) < 8e-5    # the solver's midpoints lie on the chords: the size that the knob's help names
end
end
