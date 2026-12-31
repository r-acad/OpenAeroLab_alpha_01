# gates.jl <repo> <section:alpha[:flap],...> <old|new,...> <levels>: both sets of automatic checks that Airfoil Lab's worker applies to the blunt-edge mesh (with the flap's plate cut in)
include("meshes.jl");include("nose.jl");isdefined(Main,:CMeshQualityMetrics) || include(joinpath(R,"src","cmesh","cmesh_quality_metrics.jl"));const Q=CMeshQualityMetrics
for c in split(ARGS[2],','),kind in split(ARGS[3],','),lev in parse.(Int,split(ARGS[4],','))
    v=split(c,':');fl=length(v)>2 ? Dict{String,Any}("gurney_height"=>parse(Float64,v[3]),"gurney_mode"=>"lower") : Dict{String,Any}();name=basename(v[1])*" a"*v[2]*(length(v)>2 ? " flap "*v[3] : "")
    try
        b,k,_,_=new_or_old(String(v[1]),parse(Float64,v[2]),String(kind),lev;flow=fl);b=PBCav.freeair_blocks(b);plan=nothing
        length(v)>2 && ((b,plan)=PBCav.apply_baffle(b,k))
        a=PBCav.mesh_audit(plan===nothing ? PBCav.build_faces(b;backend=CPU()) : PBCav.build_faces(b;backend=CPU(),baffle=plan))
        bad=[@sprintf("%s %.4g>%.4g",n,x,l) for (n,x,l,p) in PBCav.mesh_audit_gates(a) if !p];s=Q.quality_summary(b.X,b.Y,b.NIW,b.NIF;strip=(X=b.Xs,Y=b.Ys));bad2=Q.gate_failures(Q.quality_gates(s;cavitating=false,strip_grade=true))
        @printf("%-22s %-4s L%d cells %7d nose turn %5.2f angle %5.2f skew %.3f growth %.3f/%.3f wall %.3f base %.3f volume %.3f | %s\n",name,kind,lev,a.cells,PBCav.wall_turn(b),a.theta_max,a.skew_of_max,a.rn_band_max,a.rn_out_max,a.rt_foil_max,base_ratio(b),a.VR_max,isempty(bad)&&isempty(bad2) ? "PASS" : "FAIL "*join(vcat(bad,bad2),"; "))
    catch e;println(name," ",kind," L",lev," FAILED ",first(sprint(showerror,e),500));end;flush(stdout)
end
