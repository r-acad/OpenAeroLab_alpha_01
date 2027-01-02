# Settings of the CPU octree D3Q19 solver: a wrong, misspelt or impossible setting stops the run with its own name in the
# message, an unusual one acts as written; the box leaves the room asked for around the body as it stands in the flow; the
# fingerprint of a case changes with the flow and not with pictures, threads or output.
#   julia --project=src/octree_q19 tools/tests/q19_settings.jl
using Test
using OctreeQ19
const G = OctreeQ19
const PRIVATE = get(ENV, "LUDWIG_PRIVATE_ROOT", normpath(joinpath(@__DIR__, "..", "..", "..", "02_PRIVATE_PROJECT_DEVELOPMENT")))
const DIR = mktempdir(mkpath(joinpath(PRIVATE, "TEMP_DELETEABLE", "q19_tests")); prefix="settings_")

function boxtris(lo, hi)
    v = [(x, y, z) for z in (lo[3], hi[3]) for y in (lo[2], hi[2]) for x in (lo[1], hi[1])]; tri = G.Tri[]
    for f in ((1, 3, 7, 5), (2, 6, 8, 4), (1, 5, 6, 2), (3, 4, 8, 7), (1, 2, 4, 3), (5, 7, 8, 6)); push!(tri, (v[f[1]], v[f[2]], v[f[3]])); push!(tri, (v[f[1]], v[f[3]], v[f[4]])); end
    tri
end
# the box from the plane y = 0 on, the same with its other half, the half past the plane by rounding, off it, and on its other side
for (file, lo, hi) in (("model.stl", 0.0, 0.5), ("whole.stl", -0.5, 0.5), ("rounded.stl", -1e-7, 0.5), ("apart.stl", 0.1, 0.5), ("other.stl", -0.5, 1e-7)); open(joinpath(DIR, file), "w") do io
    println(io, "solid b"); for t in boxtris((0.0, lo, 0.0), (1.0, hi, 0.25)); println(io, "facet normal 0 0 0\nouter loop"); for v in t; println(io, "vertex ", join(v, " ")); end; println(io, "endloop\nendfacet"); end; println(io, "endsolid b")
end; end
const BASE = """
basic:
  stl_file: [model.stl]
  reference_chord: 1.0
  reference_length_for_meshing: 1.0
  alpha: 0.0
  fluid: {density: 1.225, kinematic_viscosity: 0.000015, speed_of_sound: 343.0}
  flow: {velocity: 10.0}
  simulation: {build_only: false, steps: 10}
advanced:
  domain: {upstream: 1.0, downstream: 1.0, lateral: 1.0, height: 1.0}
  refinement: {symmetric_analysis: false}
octree_q19:
  precision: f32
  mesh: {levels: 2, finest_dx_m: 0.0625, band_fine: 3, band: 3, wake: {length: 0.0}}
  numerics: {hrr_sigma: 0.98, sgs: wale, u_lattice: 0.08}
  walls: {wall_function: {enabled: false}}
  sponge: {strength: 0.05}
"""
load(text) = (write(joinpath(DIR, "config.yaml"), text); G.load_case(DIR))
"The valid case file with one thing changed."
rep(p...) = (t = replace(BASE, p...); t == BASE ? error("the replacement $(p) did not act") : t)
"Without `f`: the file must be refused with a message that holds `name`. With `f`: it must be read, and `f` of the case must give `want`."
function check(label, text, name, f=nothing, want=nothing)
    r = try (load(text), "") catch e; (nothing, sprint(showerror, e)) end
    ok = f === nothing ? (r[1] === nothing && occursin(name, r[2])) : (r[1] !== nothing && f(r[1]) == want)
    ok || println(label, ": ", r[1] === nothing ? "refused: " * first(split(r[2], "\n")) : f === nothing ? "accepted" : "read as $(f(r[1]))")
    @test ok
end

@testset "every setting acts as written or is refused by name" begin
    WF = "walls: {wall_function: {enabled: false}}"
    check("wall_function: true", rep(WF => "walls: {wall_function: true}"), "octree_q19.walls.wall_function")
    check("wall_function: {enable: true}", rep("{enabled: false}" => "{enable: true}"), "octree_q19.walls.wall_function.enable")
    check("wall_function: {enabled: on}", rep("{enabled: false}" => "{enabled: on}"), "", c -> c.walls.wall_function, true)
    check("wall_function: {enabled: maybe}", rep("{enabled: false}" => "{enabled: maybe}"), "octree_q19.walls.wall_function.enabled")
    check("sponge: 0.1", rep("sponge: {strength: 0.05}" => "sponge: 0.1"), "octree_q19.sponge")
    check("sponge: {thickness: 1}", rep("sponge: {strength: 0.05}" => "sponge: {strength: 0.2, thickness: 1.0}"), "octree_q19.sponge.thickness")
    check("sponge: {strength: 3}", rep("strength: 0.05" => "strength: 3.0"), "octree_q19.sponge.strength")
    check("precision: double", rep("precision: f32" => "precision: double"), "", c -> c.precision, Float64)
    check("precision: Float64", rep("precision: f32" => "precision: Float64"), "", c -> c.precision, Float64)
    check("precision: f16", rep("precision: f32" => "precision: f16"), "octree_q19.precision")
    check("y_min and y_max periodic", BASE * "  boundaries: {y_min: periodic, y_max: periodic}\n", "", c -> (c.mesh.faces[3:4], c.mesh.periodic), ((:periodic, :periodic), (false, true, false)))
    check("y_min periodic alone", BASE * "  boundaries: {y_min: periodic}\n", "y_min")
    check("mesh.periodic: [true, true]", rep("levels: 2," => "levels: 2, periodic: [true, true],"), "octree_q19.mesh.periodic")
    check("mesh.periodic y, boundaries y_min slip", replace(rep("levels: 2," => "levels: 2, periodic: [false, true, false],"), r"\z" => "  boundaries: {y_min: slip}\n"), "y_min")
    check("z_walls: symmetry", rep("  refinement: {" => "  boundary: {z_walls: symmetry}\n  refinement: {"), "advanced.boundary.z_walls")
    check("y_max: symmetry", BASE * "  boundaries: {y_max: symmetry}\n", "y_max")
    check("z_min: ground", BASE * "  boundaries: {z_min: ground}\n", "z_min")
    check("band_fine: 1", rep("band_fine: 3" => "band_fine: 1"), "octree_q19.mesh.band_fine")
    check("band: 0", rep("band: 3" => "band: 0"), "octree_q19.mesh.band")
    check("kinematic_viscosity: 0", rep("0.000015" => "0"), "basic.fluid.kinematic_viscosity")
    check("kinematic_viscosity: -0.000015", rep("0.000015" => "-0.000015"), "basic.fluid.kinematic_viscosity")
    check("kinematic_viscosity: 1e-5", rep("0.000015" => "1e-5"), "", c -> c.flow.nu, 1e-5)
    check("density: 0", rep("density: 1.225" => "density: 0"), "basic.fluid.density")
    check("numerics: {u_latice: 0.02}", rep("u_lattice: 0.08" => "u_latice: 0.02"), "u_latice")
    check("numerics: {body_force: [...]}", rep("u_lattice: 0.08" => "u_lattice: 0.08, body_force: [0.00001, 0, 0]"), "octree_q19.numerics.body_force")
    check("symmetric_analysis: true, beta: 5", replace(rep("symmetric_analysis: false" => "symmetric_analysis: true"), "alpha: 0.0" => "beta: 5.0"), "basic.beta")
    check("symmetric_analysis: maybe", rep("symmetric_analysis: false" => "symmetric_analysis: maybe"), "advanced.refinement.symmetric_analysis")
    check("ground, alpha: 5", replace(rep("symmetric_analysis: false" => "symmetric_analysis: ground"), "alpha: 0.0" => "alpha: 5.0"), "basic.alpha")
    check("basic.reference_chrod", rep("reference_chord" => "reference_chrod"), "basic.reference_chrod")
    check("octree_q19.chekpoint", BASE * "  chekpoint: {keep: 3}\n", "octree_q19.chekpoint")
    check("sgs: walle", rep("sgs: wale" => "sgs: walle"), "octree_q19.numerics.sgs")
    check("hrr_sigma: 0.3", rep("hrr_sigma: 0.98" => "hrr_sigma: 0.3"), "octree_q19.numerics.hrr_sigma")
    check("plane {plane: xz, z: 1}", rep("  refinement: {" => "  slice: {planes: [{plane: xz, z: 1.0}]}\n  refinement: {"), "advanced.slice.planes")
    check("region with a misspelt name", rep("levels: 2," => "levels: 2, regions: [{type: box, min: [0,0,0], mx: [1,1,1]}],"), "regions[1].mx")
    check("a name of another lattice solver", rep("  refinement: {" => "  gpu: {async_depth: 3}\n  refinement: {"), "", c -> G.unread_settings(c.raw), ["advanced.gpu"])
    check("collision: rr (an earlier name)", rep("hrr_sigma: 0.98" => "collision: rr"), "", c -> c.numerics.hrr_sigma, 1.0)
    check("collision: rr with hrr_sigma 0.98", rep("hrr_sigma: 0.98" => "collision: rr, hrr_sigma: 0.98"), "collision rr")
    check("walls: {scheme: bounce_back}", rep("walls: {" => "walls: {scheme: bounce_back, "), "octree_q19.walls.scheme")
    # a misspelt block at the top would drop everything in it
    check("advancd:", rep("advanced:" => "advancd:"), "advancd is not a setting")
    check("Advanced:", rep("advanced:" => "Advanced:"), "Advanced is not a setting")
    check("basics: beside basic", BASE * "basics: {alpha: 5.0}\n", "", c -> G.unread_settings(c.raw), ["basics"])
    check("a block of another program", BASE * "notes: {author: none}\n", "", c -> G.unread_settings(c.raw), ["notes"])
    # two places that say different things of the same face
    half = rep("symmetric_analysis: false" => "symmetric_analysis: true"); bound(t) = rep("  refinement: {" => "  boundary: {$t}\n  refinement: {")
    check("half model, y_min slip", half * "  boundaries: {y_min: slip}\n", "contradicts itself")
    check("half model, y_min symmetry", half * "  boundaries: {y_min: symmetry}\n", "", c -> c.mesh.faces[3], :symmetry)
    check("whole model, y_min symmetry", BASE * "  boundaries: {y_min: symmetry}\n", "contradicts itself")
    check("ground, y_min freestream", rep("symmetric_analysis: false" => "symmetric_analysis: ground") * "  boundaries: {y_min: freestream}\n", "contradicts itself")
    check("z_walls noslip, z_min slip", bound("z_walls: noslip") * "  boundaries: {z_min: slip}\n", "contradicts itself")
    check("z_walls noslip, z_min noslip", bound("z_walls: noslip") * "  boundaries: {z_min: noslip}\n", "", c -> c.mesh.faces[5:6], (:noslip, :noslip))
    check("z_walls noslip, periodic in z", replace(bound("z_walls: noslip"), "levels: 2," => "levels: 2, periodic: [false, false, true],"), "contradicts itself")
    check("periodic_y, mesh.periodic without y", replace(bound("periodic_y: true"), "levels: 2," => "levels: 2, periodic: [false, false, false],"), "contradicts itself")
    check("free stream around, z walls slip", bound("transverse_freestream: true, z_walls: slip"), "", c -> c.mesh.faces[3:6], (:freestream, :freestream, :slip, :slip))
    # the area left out is that of the whole model, whose loads are given
    check("area of a half body", half, "", c -> c.reference_area, 0.25)
    check("area of a whole body in a half model", replace(half, "model.stl" => "whole.stl"), "", c -> c.reference_area, 0.25)
    check("area of a whole model", BASE, "", c -> c.reference_area, 0.125)
    for (file, area) in (("rounded.stl", 0.25), ("apart.stl", 0.2), ("other.stl", 0.25)); check("area of a half body, $file", replace(half, "model.stl" => file), "", c -> round(c.reference_area; sigdigits=5), area); end
    # places outside the box, and boxes inside out
    check("region with min above max", rep("levels: 2," => "levels: 2, regions: [{type: box, min: [1,1,1], max: [0,0,0]}],"), "regions[1]")
    check("region outside the box", rep("levels: 2," => "levels: 2, regions: [{type: sphere, center: [50,1,1], radius: 1.0}],"), "regions[1]")
    check("plane outside the box", rep("  refinement: {" => "  slice: {planes: [{plane: xz, y: 99.0}]}\n  refinement: {"), "advanced.slice.planes")
    far = load(BASE).mesh.domain[2]; plane(y) = rep("  refinement: {" => "  slice: {planes: [{plane: xz, y: $y}]}\n  refinement: {")      # the app's rounding can put a plane just beyond the face
    check("plane on the far face, rounded up", plane(far + 1e-9), "", c -> c.outputs.planes[1].position_m, far)
    check("plane beyond the far face", plane(far + 1e-6), "advanced.slice.planes")
    check("plane with a second place", rep("  refinement: {" => "  slice: {planes: [{plane: xz, y: 0.5, z: 3}]}\n  refinement: {"), "advanced.slice.planes.z")
    check("two surface files", rep("stl_file: [model.stl]" => "stl_file: [model.stl, other.stl]"), "basic.stl_file")
    check("sponge faces farfield (an earlier name)", rep("strength: 0.05" => "strength: 0.05, faces: farfield"), "", c -> c.sponge_strength, 0.05)
    check("sponge faces inlet", rep("strength: 0.05" => "strength: 0.05, faces: inlet"), "octree_q19.sponge.faces")
end

@testset "the room asked for around the body: $label" for (label, text) in (
        ("alpha 0", BASE), ("alpha 60", rep("alpha: 0.0" => "alpha: 60.0")), ("alpha 90", rep("alpha: 0.0" => "alpha: 90.0")), ("beta 30", rep("alpha: 0.0" => "beta: 30.0")),
        ("ground, y up", rep("symmetric_analysis: false" => "symmetric_analysis: ground", "  alpha: 0.0" => "  alpha: 0.0\n  ground_up_axis: y")),
        ("ground, z up", rep("symmetric_analysis: false" => "symmetric_analysis: ground", "  alpha: 0.0" => "  alpha: 0.0\n  ground_up_axis: z")))
    c = load(text); tri, = G.placed_triangles(c); lo, hi = G.bounds(tri); d = c.mesh.domain
    coarse = c.mesh.dx_finest * 2.0^(c.mesh.levels - 1); ground = c.mesh.faces[3] == :ground        # 1 m asked on every side, at most two coarsest cells more given
    room = (lo[1], d[1] - hi[1], lo[2], d[2] - hi[2], lo[3], d[3] - hi[3])
    for i in 1:6
        @test i == 3 && ground ? abs(room[i]) < 1e-9 : 1 - 1e-9 <= room[i] <= 1 + 2coarse + 1e-9
    end
    @test room[5] ≈ room[6] atol = 1e-9
end

@testset "fingerprint" begin
    text = BASE * "  checkpoint: {every_minutes: 30, keep: 2}\n  threads: 8\n"; sha = load(text).config_sha
    for (change, same) in (("keep: 2" => "keep: 3", true), ("threads: 8" => "threads: 16", true), ("steps: 10" => "steps: 20", true),
                           ("  checkpoint:" => "  outputs: {surface_lbmp: false}\n  checkpoint:", true), ("steps: 10" => "steps: 10, slice_output_freq: 5", true),
                           ("0.000015" => "0.000016", false), ("finest_dx_m: 0.0625" => "finest_dx_m: 0.05", false),
                           ("  checkpoint:" => "  outputs: {averaging_start_ctu: 2}\n  checkpoint:", false))
        @test occursin(change[1], text) && (load(replace(text, change)).config_sha == sha) == same
    end
end
