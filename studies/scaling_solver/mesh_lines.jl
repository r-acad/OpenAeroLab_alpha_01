# Cells and longest mesh lines of the app's blunt-edge meshes (built on the CPU).   mesh_lines.jl <repo> <input.toml with C+H knobs> <foil> <level>...
include(joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav","PBCav.jl"));const P=PBCav;using TOML,KernelAbstractions
const C=TOML.parsefile(ARGS[2])
for lev in ARGS[4:end]
    e=merge(Dict{String,String}(k=>string(v) for (k,v) in C["knobs"]),Dict("PB_FOIL"=>ARGS[3],"PB_MESH_LEVEL"=>lev,"PB_BACKEND"=>"cpu","PB_DOMAIN"=>"freeair","PB_STOP"=>"run"));delete!(e,"PB_SPEED");delete!(e,"PB_LINE_SOLVER")
    k,src=P.read_knobs(e);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(P.subdivide(b,k["PB_MESH_LEVEL"]))
    plan=nothing;haskey(e,"PB_BAFFLE") && ((b,plan)=P.apply_baffle(b,k));m=plan===nothing ? P.build_faces(b;backend=CPU()) : P.build_faces(b;backend=CPU(),baffle=plan)
    f(s)=(l=P.line_family(m,s;backend=CPU());string(l.nlines," lines, longest ",l.maxlen));println("level ",lev,": ",m.nc," cells; wall-normal ",f(:j),"; along the wall ",f(:i))
end
