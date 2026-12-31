# meshes.jl <repo> <sections, comma separated> <alpha> [levels]: Airfoil Lab's blunt-edge low-speed mesh (its own settings) with straight and with smooth refinement: the quality measures
const R=ARGS[1];include(joinpath(R,"apps","airfoil_web","src","backends","cfd_backend.jl"));const B=CFDBackend
isdefined(Main,:PBCav) || include(joinpath(R,"solvers","pbcav_s1030","src","pbcav","PBCav.jl"));using Printf,KernelAbstractions
"Blocks before refinement, the knobs and the mesh call of an app request (section id or file; flap optional)."
function setup(sec,al;res="standard",flow=Dict{String,Any}(),old=true)
    dir=mktempdir();naca=occursin(r"^\d{4}$",sec);src=naca ? Dict{String,Any}("kind"=>"naca4","id"=>sec) : Dict{String,Any}("kind"=>"dat","id"=>basename(sec))
    fl=merge(Dict{String,Any}("reynolds"=>3e6,"alpha_deg"=>al,"lowspeed_topology"=>"ch_native","lowspeed_resolution"=>res),flow)
    ls=B.lowspeed_ch_configuration(fl);f,_,gap=B._lowspeed_ch_geometry(Dict("airfoil"=>src,"flow"=>fl),naca ? "" : sec,dir,fl)
    kn=merge(B._lowspeed_ch_knobs(ls,gap),Dict("PB_DOMAIN"=>"freeair","PB_FOIL"=>f,"PB_ALPHA"=>string(al),"PB_RE"=>"3e6"),old ? Dict("PB_MESH_LE_DS"=>"0","PB_MESH_REFINE"=>"midpoint") : Dict{String,String}())   # the old mesh, whatever the app now asks
    k,s=PBCav.read_knobs(kn);call=PBCav.mesh_call(k,s);b=PBCav.cblocks(PBCav.generate_v1(call);label="m");r=PBCav.remap_spec(k)
    (r===nothing ? b : PBCav.remap_columns(b,r).blocks),k,call,s
end
faces(b)=PBCav.build_faces(PBCav.freeair_blocks(b);backend=CPU())
"Largest ratio of consecutive base cells."
function base_ratio(b);d=[hypot(b.Xs[1,j+1]-b.Xs[1,j],b.Ys[1,j+1]-b.Ys[1,j]) for j in 1:b.NS];maximum(max(d[j+1]/d[j],d[j]/d[j+1]) for j in 1:b.NS-1);end
function row(tag,b)
    a=PBCav.mesh_audit(faces(b));g=PBCav.mesh_audit_gates(a);bad=[@sprintf("%s %.4g>%.4g",n,v,l) for (n,v,l,p) in g if !p]
    @printf("%-22s cells %6d nose turn %5.2f deg | angle %5.2f skew %.3f | growth normal %.4f outer %.4f wall %.4f wake %.4f base %.4f | volume %.3f | corner %5.1f..%5.1f | first cell %.3e | %s\n",tag,a.cells,PBCav.wall_turn(b),a.theta_max,a.skew_of_max,a.rn_band_max,a.rn_out_max,a.rt_foil_max,a.rt_cut_max,base_ratio(b),a.VR_max,a.angle_min,a.angle_max,a.dn1_wall,isempty(bad) ? "PASS" : "FAIL "*join(bad,"; "));flush(stdout)
end
if abspath(PROGRAM_FILE)==@__FILE__
    al=parse(Float64,ARGS[3]);L=length(ARGS)>3 ? parse(Int,ARGS[4]) : 1
    for sec in split(ARGS[2],',')
        b,k,call=setup(String(sec),al);n=basename(sec);row("$n parent",b);c=PBCav.section_curve(PBCav.foil_path(call))
        for l in 1:L;row("$n level $l straight",PBCav.subdivide(b,l));s,rec=PBCav.refine_curve(b,c,l);row("$n level $l smooth",s);println("   wall nodes within ",rec[end].wall_offset,", new ones moved by at most ",rec[end].wall_move);end
    end
end
