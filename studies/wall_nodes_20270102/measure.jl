# measure.jl <repository> : PLAN.md, distance of every wall node from the section's curve and from its definition, on the meshes of the app. No flow. julia --project=<repository>/third_party/JXfoil measure.jl <repository>
using Printf; const ROOT = abspath(ARGS[1]); push!(LOAD_PATH, joinpath(ROOT, "solvers", "pbcav_s1030", "src", "pbcav")); ENV["LUDWIG_PRIVATE_ROOT"] = mktempdir()
using KernelAbstractions; include(joinpath(ROOT, "solvers", "pbcav_s1030", "src", "pbcav", "PBCav.jl")); include(joinpath(ROOT, "apps", "airfoil_web", "src", "server.jl")); const A = AirfoilWeb; const B = A.CFDBackend; const P = PBCav; const E = P.ElementMesh
quiet(f) = redirect_stdout(f, devnull)
"The app's wall of a case: request -> the server's own record -> section file -> knobs -> mesh. Returns the blocks, the file the mesh maker read, and the knobs."
function app_mesh(foil, res; topology = "auto", flow = Dict()); dir = mktempdir()
    c = A._validated_case(Dict("airfoil" => foil, "backends" => ["lowspeed"], "flow" => merge(Dict{String,Any}("reynolds" => 3e6, "alpha_deg" => 2.0, "lowspeed_resolution" => res, "lowspeed_topology" => topology), flow)))
    af = c["airfoil"]; path = joinpath(dir, "airfoil.dat"); A._save_geometry(A.AirfoilJXBackend.resolve_airfoil(af).airfoil, path); fl = B._lowspeed_resolve_flow(af, path, c["flow"]); ls = B.lowspeed_configuration(fl)
    if fl["lowspeed_topology"] == "ch_native"
        f, _, gap = B._lowspeed_ch_geometry(c, path, dir, fl); kn = merge(B._lowspeed_ch_knobs(ls, gap), Dict("PB_FOIL" => f))
    else
        f, _ = B._lowspeed_geometry(c, path, dir, joinpath(ROOT, "solvers", "pbcav_s1030")); i = B._lowspeed_input(joinpath(ROOT, "solvers", "pbcav_s1030"), "-", f, ls, 2.0, dir; mesh_only = true)
        kn = merge(Dict{String,String}("PB_MESH" => i["mesh"], "PB_MESH_LE_DS" => string(i["le_ds"]), "PB_MESH_TE_BASE" => "0", "PB_FOIL" => String(f)), Dict{String,String}(k => string(v) for (k, v) in i["knobs"]))
    end
    k, src = P.read_knobs(merge(kn, Dict("PB_DOMAIN" => "freeair", "PB_ALPHA" => "2", "PB_RE" => "3e6"))); call = P.mesh_call(k, src); b = P.cblocks(P.generate_v1(call); label = "w"); r = P.remap_spec(k); r === nothing || (b = P.remap_columns(b, r).blocks)
    b = P.freeair_blocks(P.refine_blocks(b, k, call)); b, plan = P.apply_baffle(b, k); (; b, foil = String(f), k, call)
end
"Largest distance of the wall nodes from the curve, found along the curve, and where."
function off_curve(x, y, c); s = 0.0; w = (0.0, NaN); for i in eachindex(x); g = i == 1 ? 0.0 : s + hypot(x[i] - x[i-1], y[i] - y[i-1]); s, d = P.nearest_arc(c, x[i], y[i], g, s); d > w[1] && (w = (d, x[i])); end; w; end
wall(b) = (w = b.NIW+1:b.NIW+b.NIF+1; (b.X[w, 1], b.Y[w, 1]))
"Distance from a NACA four-digit section given by its formula (a: last thickness coefficient), by a search on each side."
function off_naca(x, y, code, a4); m, p, t = parse(Int, code[1:1])/100, parse(Int, code[2:2])/10, parse(Int, code[3:4])/100
    yc(q) = m == 0 ? 0.0 : q < p ? m/p^2*(2p*q - q^2) : m/(1 - p)^2*(1 - 2p + 2p*q - q^2); dy(q) = m == 0 ? 0.0 : q < p ? 2m/p^2*(p - q) : 2m/(1 - p)^2*(p - q); yt(q) = 5t*(.2969sqrt(q) - .1260q - .3516q^2 + .2843q^3 - a4*q^4)
    at(u, side) = (q = u^2; th = atan(dy(q)); (q - side*yt(q)*sin(th), yc(q) + side*yt(q)*cos(th))); best = (0.0, NaN)
    for (X, Y) in zip(x, y); dm = Inf; for side in (1, -1); f(u) = (r = at(clamp(u, 0, 1), side); hypot(r[1] - X, r[2] - Y)); u0 = sqrt(clamp(X, 0, 1)); g = range(max(u0 - .1, 0), min(u0 + .1, 1); length = 201); k = argmin(f.(g)); lo, hi = g[max(k - 1, 1)], g[min(k + 1, 201)]
        for _ in 1:80; a = lo + .381966(hi - lo); c = lo + .618034(hi - lo); f(a) < f(c) ? (hi = c) : (lo = a); end; dm = min(dm, f((lo + hi)/2)); end; dm > best[1] && (best = (dm, X)); end; best; end
line(name, b, o, d) = (@printf("%-44s %5d wall nodes, off the curve %.2e at x %.4f%s\n", name, b, o..., d === nothing ? "" : @sprintf(", off the formula %.2e at x %.4f", d...)); flush(stdout))
function one(name, foil, res; formula = nothing, kw...); q = try; quiet(() -> app_mesh(foil, res; kw...)); catch e; println(name, " ", res, ": NO MESH ", first(sprint(showerror, e), 200)); return; end
    x, y = wall(q.b); line("$name, $res, $(get(q.k, "PB_MESH_TE_BASE", 0) == 0 ? "C" : "C+H")", length(x), off_curve(x, y, P.section_curve(q.foil)), formula === nothing ? nothing : off_naca(x, y, formula...)); end
naca(c) = Dict("kind" => "naca4", "id" => c); dat(f) = (q = B.CMeshGen.read_airfoil_dat(f); Dict("kind" => "dat", "name" => basename(f), "coordinates" => Dict("x" => q.x, "y" => q.y))); ctl(f, a) = merge(f, Dict("control" => Dict{String,Any}("hinge" => .75, "angle_deg" => a)))
"Coordinates of a NACA four-digit section with a closed edge, as a file a user would bring in."
function closed(code; n = 200); m, p, t = parse(Int, code[1:1])/100, parse(Int, code[2:2])/10, parse(Int, code[3:4])/100; x = [(1 - cospi(k/n))/2 for k in 0:n]
    yc(q) = m == 0 ? 0.0 : q < p ? m/p^2*(2p*q - q^2) : m/(1 - p)^2*(1 - 2p + 2p*q - q^2); dy(q) = m == 0 ? 0.0 : q < p ? 2m/p^2*(p - q) : 2m/(1 - p)^2*(p - q); yt(q) = q == 1 ? 0.0 : 5t*(.2969sqrt(q) - .1260q - .3516q^2 + .2843q^3 - .1036q^4)
    at(q, s) = (th = atan(dy(q)); (q - s*yt(q)*sin(th), yc(q) + s*yt(q)*cos(th))); pts = vcat([at(q, 1) for q in reverse(x)], [at(q, -1) for q in x[2:end]])
    Dict("kind" => "dat", "id" => "closed$code.dat", "name" => "closed$code.dat", "coordinates" => Dict("name" => "closed$code", "x" => first.(pts), "y" => last.(pts))); end
const PART = length(ARGS) > 1 ? ARGS[2] : "all"; on(p) = PART in ("all", p)
on("closed") && for r in ("standard", "fine"); for c in ("0012", "2412", "4415"); one("closed NACA $c", closed(c), r; formula = (c, .1036)); end; end
on("thick") && for r in ("standard", "fine"); for c in ("0012", "2412", "4415"); one("NACA $c", naca(c), r; formula = (c, .1015)); end; end
on("control") && for r in ("standard", "fine"); one("NACA 2412, control +20", ctl(naca("2412"), 20.), r); one("NACA 2412, control -15", ctl(naca("2412"), -15.), r); end
on("closedcontrol") && for r in ("standard", "fine"); one("closed NACA 2412, control +20", ctl(closed("2412"), 20.), r); one("closed NACA 2412, control -15", ctl(closed("2412"), -15.), r); end
on("gurney") && for r in ("standard", "fine"); one("NACA 2412, Gurney 1 %", naca("2412"), r; flow = Dict("gurney_height" => .01, "gurney_mode" => "lower"), formula = ("2412", .1015)); end
if on("parts")
    sec(m, p, t, c; n = 60) = (x = [(1 - cospi(k/n))/2 for k in 0:n]; yt = [5t*(.2969sqrt(s) - .1260s - .3516s^2 + .2843s^3 - .1015s^4) for s in x]; yc = [m == 0 ? 0. : s < p ? m/p^2*(2p*s - s^2) : m/(1 - p)^2*(1 - 2p + 2p*s - s^2) for s in x]; (c .* [reverse(x); x[2:end]], c .* [reverse(yc .- yt); (yc .+ yt)[2:end]]))
    M, F, S = P.element_outline(sec(.02, .4, .12, 1.)...; tol = 2e-5), P.element_outline(sec(0., .4, .12, .3)...; tol = 2e-5), P.element_outline(sec(.08, .4, .12, .15)...; tol = 2e-5); two = [M, P.in_slot(F, P.trailing_edge(M), 30., .02, .01)]; three = [P.ahead_of(S, M, 25., .015, .01); two]
    for (n, o) in (("main and flap", two), ("slat, main and flap", three)), fine in (1, 2); for (k, b) in enumerate(E.element_blocks(o; fine)); w = b.nw+1:size(b.X, 1)-b.nw; x, y = b.X[w, 1], b.Y[w, 1]; L = o[k].s[end]; worst = (0., NaN); s = 0.
        for i in eachindex(x); s0 = i == 1 ? 0. : s + hypot(x[i] - x[i-1], y[i] - y[i-1]); f(q) = (r = E.at(o[k], clamp(q, 0, L)); hypot(r[1] - x[i], r[2] - y[i])); h = .002; g = range(max(s0 - h, 0), min(s0 + h, L); length = 41); j = argmin(f.(g)); lo, hi = g[max(j - 1, 1)], g[min(j + 1, 41)]
            for _ in 1:90; a = lo + .381966(hi - lo); c = lo + .618034(hi - lo); f(a) < f(c) ? (hi = c) : (lo = a); end; s = (lo + hi)/2; f(s) > worst[1] && (worst = (f(s), x[i])); end; line("$n, fine=$fine, part $k", length(x), worst, nothing); end; end
end
if on("midpoint"); q = quiet(() -> app_mesh(naca("2412"), "standard")); k = merge(q.k, Dict{String,Any}("PB_MESH_REFINE" => :midpoint)); b = P.remap_columns(P.cblocks(P.generate_v1(q.call); label = "m"), P.remap_spec(k)).blocks; b = quiet(() -> P.refine_blocks(b, k, q.call)); x, y = wall(b); line("midpoint refinement (not the app)", length(x), off_curve(x, y, P.section_curve(q.foil)), nothing)
    x, y = wall(q.b); i = length(x) ÷ 3; t = (x[i+1] - x[i-1], y[i+1] - y[i-1]); n = hypot(t...); x[i] -= 1e-9*t[2]/n; y[i] += 1e-9*t[1]/n; line("a node moved by 1e-9 (must be found)", length(x), off_curve(x, y, P.section_curve(q.foil)), nothing); end
