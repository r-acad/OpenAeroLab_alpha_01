# Plant one fault in a copy of the octree solver: julia plant.jl <copy's src folder> <fault>. Every text to be changed must be
# there exactly as often as said. The first eight are those of review O that all tests of the repository let pass, written for the repaired source.
const FAULTS = Dict(
    "cross_force"   => [("stream.jl", "acc[3, col] += F[3]", "acc[3, col] -= F[3]", 1)],
    "lift_side"     => [("io_run.jl", "lift, side = ground ? (F[2], -F[3]) : (F[3], F[2])", "lift, side = ground ? (F[2], -F[3]) : (F[2], F[3])", 1)],
    "half_newtons"  => [("run.jl", "    st.cfg.flow.density * dx1^3 * sc.velocity_scale / dt1", "    0.5 * st.cfg.flow.density * dx1^3 * sc.velocity_scale / dt1", 1)],
    "alpha_sign"    => [("config.jl", "x1 = ca * v[1] + sa * v[3]; y1 = v[2]; z1 = -sa * v[1] + ca * v[3]", "x1 = ca * v[1] - sa * v[3]; y1 = v[2]; z1 = sa * v[1] + ca * v[3]", 1)],
    "ground_slips"  => [("octree.jl", "face_mask(faces, (:symmetry, :slip))", "face_mask(faces, (:symmetry, :slip, :ground))", 1), ("octree.jl", "face_mask(faces, (:noslip, :ground))", "face_mask(faces, (:noslip,))", 1)],
    "symmetry_open" => [("octree.jl", "face_mask(faces, (:symmetry, :slip))", "face_mask(faces, (:slip,))", 1), ("octree.jl", "face_mask(faces, (:symmetry,))", "face_mask(faces, ())", 1)],
    "sponge_rest"   => [("stream.jl", "feq_shifted(i, one(T), uinlet[1], uinlet[2], uinlet[3], usq_inlet)", "feq_shifted(i, one(T), zero(T), zero(T), zero(T), zero(T))", 1)],
    "stabiliser"    => [("stream.jl", "one(T) / omega) : (", "-one(T) / omega) : (", 2)],
    "flip"          => [("run.jl", "loads_flip(mesh::OctMesh) = !isempty(mesh.levels[1].cut_slot)", "loads_flip(mesh::OctMesh) = false", 1)],
    "none"          => [])
for (file, old, new, n) in FAULTS[ARGS[2]]
    p = joinpath(ARGS[1], file); s = read(p, String)
    count(old, s) == n || error("$(ARGS[2]): found $(count(old, s)) times instead of $n in $file: $old")
    write(p, replace(s, old => new))
end
println("planted ", ARGS[2])
