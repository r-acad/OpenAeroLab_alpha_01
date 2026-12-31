# growth.jl <repo> <sections> <growths>: the new Standard mesh with another growth limit in the generator (field 4 of PB_MESH); the later re-spacing keeps its own 1.10
include("meshes.jl");include("nose.jl");isdefined(Main,:CMeshQualityMetrics) || include(joinpath(R,"src","cmesh","cmesh_quality_metrics.jl"));const Q=CMeshQualityMetrics
function one(sec,g)
    dir=mktempdir();ls=B.lowspeed_ch_configuration(Dict{String,Any}("reynolds"=>3e6,"alpha_deg"=>2.,"lowspeed_topology"=>"ch_native","lowspeed_resolution"=>"standard"))
    f,_,gap=B._lowspeed_ch_geometry(Dict("airfoil"=>Dict{String,Any}("kind"=>"naca4","id"=>sec),"flow"=>Dict{String,Any}()),"",dir,Dict{String,Any}());kn=B._lowspeed_ch_knobs(ls,gap);kn["PB_MESH"]=replace(kn["PB_MESH"],",1.10,"=>",$g,")
    try
        k,s=PBCav.read_knobs(merge(kn,Dict("PB_DOMAIN"=>"freeair","PB_FOIL"=>f,"PB_ALPHA"=>"2","PB_RE"=>"3e6")));c=PBCav.mesh_call(k,s);b=PBCav.remap_columns(PBCav.cblocks(PBCav.generate_v1(c);label="m"),PBCav.remap_spec(k)).blocks
        b=PBCav.freeair_blocks(PBCav.refine_curve(b,PBCav.section_curve(f),1)[1]);a=PBCav.mesh_audit(PBCav.build_faces(b;backend=CPU()));s=Q.quality_summary(b.X,b.Y,b.NIW,b.NIF;strip=(X=b.Xs,Y=b.Ys))
        bad=vcat([@sprintf("%s %.4g>%.4g",n,x,l) for (n,x,l,p) in PBCav.mesh_audit_gates(a) if !p],Q.gate_failures(Q.quality_gates(s;cavitating=false,strip_grade=true)))
        @sprintf("%s: turn %.2f angle %.2f growth %.4f/%.4f/%.4f volume %.3f minang %.1f %s",g,PBCav.wall_turn(b),a.theta_max,a.rn_band_max,a.rn_out_max,a.rt_foil_max,a.VR_max,s.minang,isempty(bad) ? "PASS" : "FAIL "*join(bad,"; "))
    catch e;"$g: NO MESH "*first(split(sprint(showerror,e),'\n')[1],140);end
end
for sec in split(ARGS[2],','),g in split(ARGS[3],',');println(sec," ",one(String(sec),g));flush(stdout);end
