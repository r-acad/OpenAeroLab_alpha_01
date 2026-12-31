# sweep.jl <repo> <sections>: every section with the old and the new blunt-edge mesh, Standard: does it build, does it pass both sets of checks, how much does the nose turn
include("meshes.jl");include("nose.jl");isdefined(Main,:CMeshQualityMetrics) || include(joinpath(R,"src","cmesh","cmesh_quality_metrics.jl"));const Q=CMeshQualityMetrics
function one(sec,kind)
    try
        b,_,call,_=new_or_old(String(sec),2.0,kind,1);b=PBCav.freeair_blocks(b);a=PBCav.mesh_audit(PBCav.build_faces(b;backend=CPU()));s=Q.quality_summary(b.X,b.Y,b.NIW,b.NIF;strip=(X=b.Xs,Y=b.Ys))
        bad=vcat([@sprintf("%s %.4g>%.4g",n,x,l) for (n,x,l,p) in PBCav.mesh_audit_gates(a) if !p],Q.gate_failures(Q.quality_gates(s;cavitating=false,strip_grade=true)))
        @sprintf("%-4s turn %5.2f angle %5.2f %s",kind,PBCav.wall_turn(b),a.theta_max,isempty(bad) ? "PASS" : "FAIL "*join(bad,"; "))
    catch e;@sprintf("%-4s NO MESH %s",kind,first(split(sprint(showerror,e),'\n')[1],150));end
end
for sec in split(ARGS[2],',');println(basename(sec)," | ",one(sec,"old")," | ",one(sec,"new"));flush(stdout);end
