# dump_nose.jl <repo> <section> <out.jls>: node arrays of the old and the new Standard mesh, and the section's curve, for the picture
include("meshes.jl");include("nose.jl");using Serialization
d=Dict{String,Any}();for kind in ("old","new");b,_,call,_=new_or_old(ARGS[2],2.0,kind,1);d[kind]=(X=b.X,Y=b.Y,NIW=b.NIW,NIF=b.NIF,turn=PBCav.wall_turn(b));c=PBCav.section_curve(PBCav.foil_path(call));d["curve"]=[c(s) for s in range(0,c.s[end];length=20001)];end
serialize(ARGS[3],d)
