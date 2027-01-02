# Rules S4a, S4b (stored files), S6 and S7: what the reader makes of wrong, misspelt and unusual settings. Every line changes
# one thing in a valid case file. want = nothing: must be refused with a message holding `name`; otherwise the value it must give.
using OctreeQ19, Printf
const G = OctreeQ19
const DIR = mktempdir(joinpath(ENV["LUDWIG_PRIVATE_ROOT"], "TEMP_DELETEABLE"); prefix="settings_")
function boxtris(lo, hi)
    v = [(x, y, z) for z in (lo[3], hi[3]) for y in (lo[2], hi[2]) for x in (lo[1], hi[1])]; tri = G.Tri[]
    for f in ((1, 3, 7, 5), (2, 6, 8, 4), (1, 5, 6, 2), (3, 4, 8, 7), (1, 2, 4, 3), (5, 7, 8, 6)); push!(tri, (v[f[1]], v[f[2]], v[f[3]])); push!(tri, (v[f[1]], v[f[3]], v[f[4]])); end
    tri
end
open(joinpath(DIR, "model.stl"), "w") do io
    println(io, "solid b"); for t in boxtris((0.0, 0.0, 0.0), (1.0, 0.5, 0.25)); println(io, "facet normal 0 0 0\nouter loop"); for v in t; println(io, "vertex ", join(v, " ")); end; println(io, "endloop\nendfacet"); end; println(io, "endsolid b")
end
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
rep(p...) = (t = replace(BASE, p...); t == BASE ? error("the replacement $(p) did not act") : t)
bad = Ref(0)
function check(label, text, name, f=nothing, want=nothing)
    r = try (load(text), "") catch e; (nothing, sprint(showerror, e)) end
    ok = f === nothing ? (r[1] === nothing && occursin(name, r[2])) : (r[1] !== nothing && f(r[1]) == want)
    ok || (bad[] += 1)
    println(ok ? "  met   " : "  MISSED", " ", rpad(label, 62), " -> ", r[1] === nothing ? "refused: " * first(split(r[2], '\n')) : f === nothing ? "ACCEPTED" : string(f(r[1])))
end
println("S4a")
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
println("S6: room on every side, 1 m asked")
function room(label, text)
    c = load(text); tri, = G.placed_triangles(c); lo, hi = G.bounds(tri); d = c.mesh.domain; h = 2 * c.mesh.dx_finest * 2.0^(c.mesh.levels - 1)
    g = c.mesh.faces[3] == :ground
    r = (lo[1], d[1] - hi[1], lo[2], d[2] - hi[2], lo[3], d[3] - hi[3])
    ok = all(i -> i == 3 && g ? abs(r[i]) < 1e-9 : 1 - 1e-9 <= r[i] <= 1 + h + 1e-9, 1:6) && abs(r[5] - r[6]) < 1e-9; ok || (bad[] += 1)
    println(ok ? "  met   " : "  MISSED", " ", rpad(label, 30), @sprintf(" before %.4f, behind %.4f, y %.4f and %.4f, z %.4f and %.4f m; box %s", r..., string(round.(d; digits=4))))
end
for a in (0, 60, 90); room("alpha $a", replace(BASE, "alpha: 0.0" => "alpha: $a.0")); end
room("beta 30", rep("alpha: 0.0" => "beta: 30.0"))
for up in ("y", "z"); room("ground, ground_up_axis $up", replace(rep("symmetric_analysis: false" => "symmetric_analysis: ground"), "  alpha: 0.0" => "  alpha: 0.0\n  ground_up_axis: $up")); end
println("S7: fingerprint")
T = BASE * "  checkpoint: {every_minutes: 30, keep: 2}\n  threads: 8\n"; b = load(T).config_sha
for (lab, p, same) in (("checkpoint.keep 3", "keep: 2" => "keep: 3", true), ("threads 16", "threads: 8" => "threads: 16", true), ("steps 20", "steps: 10" => "steps: 20", true),
                       ("surface pictures off", "  checkpoint:" => "  outputs: {surface_lbmp: false}\n  checkpoint:", true), ("slice_output_freq 5", "steps: 10" => "steps: 10, slice_output_freq: 5", true),
                       ("viscosity", "0.000015" => "0.000016", false), ("cell size", "finest_dx_m: 0.0625" => "finest_dx_m: 0.05", false), ("start of the averages", "  checkpoint:" => "  outputs: {averaging_start_ctu: 2}\n  checkpoint:", false))
    t = replace(T, p); t == T && error("did not act: $lab"); ok = (load(t).config_sha == b) == same; ok || (bad[] += 1)
    println(ok ? "  met   " : "  MISSED", " ", rpad(lab, 30), load(t).config_sha == b ? " same" : " another")
end
println("S4b: stored case files of this solver in the private tree")
function stored(root)
    files = String[]
    for (d, dirs, names) in walkdir(root; onerror=_ -> nothing)
        filter!(x -> !(x in ("TEMP_DELETEABLE", "_records", ".git", "00_PAPERS")), dirs)
        "config.yaml" in names && occursin("octree_q19:", read(joinpath(d, "config.yaml"), String)) && push!(files, d)
    end
    files
end
n = 0; noted = String[]
for d in stored(joinpath(ENV["LUDWIG_PRIVATE_ROOT"], "validation"))
    global n += 1
    try G.load_case(d) catch e; m = first(split(sprint(showerror, e), '\n')); push!(noted, "  $(relpath(d, ENV["LUDWIG_PRIVATE_ROOT"])): $m") end
end
println("  $n files, refused: ", length(noted)); foreach(println, noted)
println(bad[] == 0 ? "ALL LINES MET" : "$(bad[]) LINES MISSED")
rm(DIR; recursive=true)
