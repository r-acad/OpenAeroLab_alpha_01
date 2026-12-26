# The smooth refinement of the blunt-edge low-speed mesh (PB_MESH_REFINE=curve) and Airfoil Lab's use of it.
using Test, Printf, KernelAbstractions
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "apps", "airfoil_web", "src", "backends", "cfd_backend.jl")); const B = CFDBackend
include(joinpath(ROOT, "solvers", "pbcav_s1030", "src", "pbcav", "PBCav.jl"))
include(joinpath(ROOT, "src", "cmesh", "cmesh_quality_metrics.jl")); const Q = CMeshQualityMetrics

"The app's knobs, the unrefined blocks and the mesh call for a section (a NACA number or a file)."
function app_mesh(section; resolution="standard", flap=0.0)
    naca = occursin(r"^\d{4}$", section); dir = mktempdir()
    flow = Dict{String,Any}("reynolds"=>3e6, "alpha_deg"=>2.0, "lowspeed_topology"=>"ch_native", "lowspeed_resolution"=>resolution)
    flap > 0 && merge!(flow, Dict("gurney_height"=>flap, "gurney_mode"=>"lower"))
    source = naca ? Dict{String,Any}("kind"=>"naca4", "id"=>section) : Dict{String,Any}("kind"=>"dat", "id"=>basename(section))
    ls = B.lowspeed_ch_configuration(flow)
    foil, _, gap = B._lowspeed_ch_geometry(Dict("airfoil"=>source, "flow"=>flow), naca ? "" : section, dir, flow)
    kn = B._lowspeed_ch_knobs(ls, gap)
    k, src = PBCav.read_knobs(merge(kn, Dict("PB_DOMAIN"=>"freeair", "PB_FOIL"=>foil, "PB_ALPHA"=>"2", "PB_RE"=>"3e6")))
    call = PBCav.mesh_call(k, src); b = PBCav.cblocks(PBCav.generate_v1(call); label="test")
    (; kn, k, call, foil, b=PBCav.remap_columns(b, PBCav.remap_spec(k)).blocks)
end
"Every failed check of the two sets the worker applies."
function failed_checks(b, k)
    b, plan = PBCav.apply_baffle(PBCav.freeair_blocks(b), k)
    m = plan === nothing ? PBCav.build_faces(b; backend=CPU()) : PBCav.build_faces(b; backend=CPU(), baffle=plan)
    s = Q.quality_summary(b.X, b.Y, b.NIW, b.NIF; strip=(X=b.Xs, Y=b.Ys))
    vcat([n for (n, _, _, ok) in PBCav.mesh_audit_gates(PBCav.mesh_audit(m)) if !ok], Q.gate_failures(Q.quality_gates(s; cavitating=false, strip_grade=true)))
end
same(a, b) = a.X == b.X && a.Y == b.Y && a.Xs == b.Xs && a.Ys == b.Ys
"Largest distance of a wall node from the section's curve."
function off_curve(b, foil)
    c = PBCav.section_curve(foil); s = 0.0; off = 0.0; w = b.NIW+1:b.NIW+b.NIF+1
    for i in w
        guess = i == first(w) ? 0.0 : s + hypot(b.X[i, 1] - b.X[i-1, 1], b.Y[i, 1] - b.Y[i-1, 1])
        s, d = PBCav.nearest_arc(c, b.X[i, 1], b.Y[i, 1], guess, s); off = max(off, d)
    end
    off
end

@testset "the four-point rule" begin
    f(t) = 0.3 - 1.7t + 0.4t^2 - 0.05t^3; v = f.(0.0:9.0)
    r = PBCav.refine_line(v, [1, 10])
    @test r[1:2:end] == v && maximum(abs(r[2k] - f(k - 0.5)) for k in 2:8) < 1e-13                 # exact for a cubic
    @test PBCav.refine_line(reverse(v), [1, 10]) == reverse(r)                                      # the same from either side
    bent = [0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0]
    @test PBCav.refine_line(bent, [1, 4, 7]) == [0, 0.5, 1, 1.5, 2, 2.5, 3, 3, 3, 3, 3, 3, 3]        # not across a corner
end

@testset "NACA $id, $res" for (id, res, limit) in (("0006", "standard", 4.8), ("2412", "standard", 4.8), ("6412", "standard", 4.8), ("2412", "fine", 2.4))
    a = app_mesh(id; resolution=res); level = a.k["PB_MESH_LEVEL"]
    @test a.kn["PB_MESH_REFINE"] == "curve" && a.kn["PB_MESH_LE_DS"] == "nose:0.08" && 2e-4 <= a.call.le_ds <= 2e-3
    b = PBCav.refine_blocks(a.b, a.k, a.call); step = 2^level
    @test b.X[1:step:end, 1:step:end] == a.b.X && b.Ys[1:step:end, 1:step:end] == a.b.Ys            # nested: the old nodes stay
    @test PBCav._strip_joined(b) && off_curve(b, a.foil) < 1e-12
    @test PBCav.wall_turn(b) < limit < PBCav.wall_turn(PBCav.subdivide(a.b, level))
    @test isempty(failed_checks(b, a.k))
end

@testset "the solver's default and refusals" begin
    a = app_mesh("2412"); k = merge(a.k, Dict{String,Any}("PB_MESH_REFINE"=>:midpoint))
    @test PBCav.read_knobs(Dict("PB_DOMAIN"=>"freeair"))[1]["PB_MESH_REFINE"] === :midpoint
    @test same(PBCav.refine_blocks(a.b, k, a.call), PBCav.subdivide(a.b, 1))
    @test same(PBCav.refine_curve(a.b, PBCav.section_curve(a.foil), 0)[1], a.b)
    @test_throws ArgumentError PBCav.refine_curve(a.b, PBCav.section_curve(app_mesh("2415").foil), 1)  # another section's curve
    @test_throws ArgumentError PBCav.refine_blocks(a.b, merge(a.k, Dict{String,Any}("PB_DOMAIN"=>:tunnel)), a.call)       # it would round a tunnel's corners
    line(env) = PBCav.knob_receipt(PBCav.read_knobs(env)..., env)
    @test !occursin("PB_MESH_REFINE", line(Dict{String,String}())) && occursin("PB_MESH_REFINE=curve", line(Dict("PB_MESH_REFINE"=>"curve")))
end

@testset "a Gurney flap; a thin base, whose check allowed less than the rounding of the coordinates" begin
    for (id, h) in (("2412", 0.01), ("2408", 0.005))
        a = app_mesh(id; flap=h); @test haskey(a.kn, "PB_BAFFLE") && isempty(failed_checks(PBCav.refine_blocks(a.b, a.k, a.call), a.k))
    end
end

@testset "a coordinate file with 61 points and five decimals" begin
    path = joinpath(mktempdir(), "coarse.dat"); af = B.CMeshGen.naca4_points(2412); n = length(af.x)
    pick = [argmin(abs.(af.x .- (1 + cos(t))/2) .+ (((i <= n ÷ 2) != (t < pi)) for i in 1:n)) for t in range(0, 2pi; length=61)]
    open(io -> (println(io, "coarse"); foreach(i -> @printf(io, "%.5f %.5f\n", af.x[i], af.y[i]), reverse(pick))), path, "w")
    a = app_mesh(path); b = PBCav.refine_blocks(a.b, a.k, a.call)
    @test off_curve(b, a.foil) < 1e-12 && isempty(failed_checks(b, a.k))
end

@testset "NACA 65(2)-415 from its published table: a thin aft part and other stations on each side" begin
    x = parse.(Float64, split("1.00000 0.95041 0.90082 0.85112 0.80130 0.75136 0.70130 0.65113 0.60087 0.55052 0.50010 0.44964 0.39915 0.34866 0.29820 0.24778 " *
                  "0.19741 0.14713 0.09699 0.07202 0.04715 0.02250 0.01035 0.00561 0.00332 0.00163 0.00049 0.00000 0.00019 0.00104 0.00249 0.00450 " *
                  "0.00706 0.00977 0.01503 0.02788 0.05321 0.07834 0.10335 0.15319 0.20289 0.25250 0.30206 0.35158 0.40108 0.45058 0.50010 0.54966 " *
                  "0.59929 0.64901 0.69882 0.74874 0.79878 0.84894 0.89922 0.94961 1.00000"))
    y = parse.(Float64, split("-0.00219 0.00833 0.01945 0.03085 0.04207 0.05287 0.06291 0.07206 0.07999 0.08644 0.09103 0.09341 0.09358 0.09169 0.08802 0.08254 " *
                  "0.07508 0.06536 0.05267 0.04481 0.03548 0.02362 0.01581 0.01161 0.00889 0.00615 0.00316 0.00000 -0.00319 -0.00623 -0.00903 -0.01146 " *
                  "-0.01328 -0.01520 -0.01793 -0.02258 -0.02923 -0.03425 -0.03839 -0.04484 -0.04964 -0.05314 -0.05554 -0.05689 -0.05714 -0.05601 -0.05331 -0.04904 " *
                  "-0.04355 -0.03726 -0.03043 -0.02346 -0.01662 -0.01032 -0.00516 -0.00208 -0.00419"))
    path = joinpath(mktempdir(), "n652415.dat"); open(io -> (println(io, "n652415"); foreach(k -> println(io, x[k], " ", y[k]), eachindex(x))), path, "w")
    a = app_mesh(path); b = PBCav.refine_blocks(a.b, a.k, a.call)
    @test off_curve(b, a.foil) < 1e-12 && isempty(failed_checks(b, a.k))
end

@testset "the nose interval: a share of the nose radius of the solver's own curve" begin
    a = app_mesh("0012"); c = PBCav.section_curve(a.foil); r = 1.1019*0.12^2
    @test a.call.le_ds == PBCav.nose_interval(c, 0.08) && 0.9 < PBCav.nose_interval(c, 0.08)/(0.08r) < 1.02
    @test PBCav.nose_interval(c, 0.5) == 2e-3 && PBCav.nose_interval(c, 0.01) == 2e-4                # its bounds
    @test_throws ArgumentError PBCav.read_knobs(Dict("PB_MESH_LE_DS"=>"nose:0"))
end

@testset "the message for a mesh outside the limits" begin
    include(joinpath(ROOT, "apps", "airfoil_web", "src", "workers", "mesh_check_words.jl"))
    s = MeshCheckWords.sentence(["G2a theta_max 67.02 > 65", "G2a theta_max=67.0234 > 65.0", "G2i minang=17.0868 < 20.0"])
    @test endswith(s, "(Create mesh shows it): lean of a cell face, degrees: 67.02 (at most 65); smallest corner of a cell, degrees: 17.087 (at least 20.0).")
end
