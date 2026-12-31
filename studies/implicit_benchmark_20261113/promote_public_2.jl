# Writes the public forms of the marched mesher and of the two-block Newton march from the private prototypes
# (14 Nov 2026). Run once from the workspace root:  julia --startup-file=no <this file>
# After this the public files are the ones to edit; the private prototypes stay as the frozen originals.
function rep(s,a,b);n=length(findall(a,s));n==1||error("expected 1 match, found $n: "*first(a,70));replace(s,a=>b);end
lab=@__DIR__;pub=normpath(joinpath(lab,"..","..","..","01_PUBLIC_PROJECT_REPOSITORY"))
unix(s)=replace(s,"\r\n"=>"\n")

# ---- marched mesher -> src/cmesh/cmesh_marched.jl (inside module CMeshGen) ----
s=unix(read(joinpath(lab,"transonic","mesh_regular.jl"),String))
k=findfirst("\"Wall-normal layer thicknesses",s);k===nothing&&error("mesher body not found")
body=s[first(k):end]
for (a,b) in ("regular_transonic_mesh"=>"marched_airfoil_mesh","regular_normal_law"=>"_marched_normal_law","_regular_single_ratio"=>"_marched_single_ratio",
        "_regular_geometric"=>"_marched_geometric","_regular_strip_parameter"=>"_marched_strip_parameter","CMeshGen."=>"")
    global body=replace(body,a=>b)
end
head="""
# Marched (offset-layer) airfoil mesh. EXPERIMENTAL AND OPT-IN: no existing mesh path calls it.
# Included into module CMeshGen.
#
# Every layer is an offset of the previous one, so the cells are regular by construction:
#   1. first line: the surface, distributed on the C2 airfoil curve by two-sided hyperbolic-tangent stretching per
#      side, and the wake line(s) with a geometric spacing matched to the trailing-edge spacing;
#   2. ONE wall-normal spacing law for all surface columns (growth g1 from dn1 to `cap`, a solved middle growth, g3);
#   3. marching: each node advances along the normal of its layer, the normals smoothed along the layer by one implicit
#      solve over a width proportional to the distance from the wall; creases are rounded and nodes may slide along
#      their layer away from the wall.
# Sharp trailing edge: one C block; the two wake rows coincide. Blunt trailing edge: the C+H topology: the C block is
# marched around the foil and two legs that leave the base corners along the wake direction, and the base's cells are
# extruded downstream between the legs as a second block, the strip.
# `wake_aspect = A`: the first-row height at a wake station is at least its spacing divided by A (instead of the wall
# spacing all the way to the outlet); with a blunt edge the strip follows the same rule and widens downstream.
# The outer boundary is the offset of the first line at distance `far`, not a rectangle.

"""
write(joinpath(pub,"src","cmesh","cmesh_marched.jl"),lstrip(head)*body)
g=joinpath(pub,"src","cmesh","cmesh_gen.jl");t=unix(read(g,String))
if !occursin("cmesh_marched.jl",t)
    t=rep(t,"include(joinpath(@__DIR__, \"cmesh_strip_refinement.jl\"))\n","include(joinpath(@__DIR__, \"cmesh_strip_refinement.jl\"))\ninclude(joinpath(@__DIR__, \"cmesh_marched.jl\"))\n")
    write(g,t)
end

# ---- two-block Newton march -> src/compressible/cmesh_steady_newton_pair_ka.jl ----
s=unix(read(joinpath(lab,"ch","pair_newton.jl"),String))
k=findfirst("struct PairSSTGeo",s);body=s[first(k):end]
body=replace(body,r"(?<!newton)_pair_"=>"_newton_pair_");body=replace(body,r"(?<![A-Za-z_])pair_"=>"newton_pair_")
body=replace(body,"PairSSTGeo"=>"NewtonPairSSTGeo")
head="""
# The pseudo-transient Newton-Krylov airfoil march (cmesh_steady_newton_ka.jl) on a C+H mesh, the topology of a blunt
# trailing edge. EXPERIMENTAL AND OPT-IN: no default solver path calls it. Included into module CMeshSolverKA.
# CPU, Float64, plain SST, the same requirements as the single-block march.
#
# Two standard blocks:
#   C  the C block (NIW wake stations, NIF surface cells). Its two wake rows j = 1 are the legs: their j = 1 faces are
#      interfaces with the strip instead of the wake cut of a sharp mesh.
#   H  the strip, stored with the BASE AS ITS WALL: i runs across the strip from the upper leg to the lower leg
#      (NS cells), j runs downstream from the base (NW cells). In this layout it is an ordinary block with NIW = 0 and
#      NIF = NS, so the wall flux, the wall loads, the SST wall rows, the wall distance and the far boundary (the
#      outlet plane) are the single-block code. Its two i ends are the interfaces. newton_pair_strip_nodes converts
#      the generators' strip (row 1 on the lower leg, column 1 on the base) to this layout.
# Coupling: ghost cells of each block hold the other block's cells; the reconstruction tables of the interface cells
# carry the true neighbour geometry; the interface flux is computed once (from the C side) and written to both blocks;
# the linear systems carry the cross-block terms explicitly. Preconditioners: the line relaxation and two-level cycle
# of the single-block march carried over to two blocks (wake lines run through the strip; the coarse level holds both
# blocks). Entry points: newton_pair_build, newton_pair_init, newton_pair_step!, newton_pair_march!,
# newton_pair_cold_run. Development results only: not validated against reference data.

"""
write(joinpath(pub,"src","compressible","cmesh_steady_newton_pair_ka.jl"),lstrip(head)*body)
g=joinpath(pub,"src","compressible","cmesh_steady_newton_ka.jl");t=unix(read(g,String))
if !occursin("cmesh_steady_newton_pair_ka.jl",t)
    t*="\ninclude(joinpath(@__DIR__, \"cmesh_steady_newton_pair_ka.jl\"))\n";write(g,t)
end
println("public files written")
