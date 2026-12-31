# direct.jl <repo> <section> <alpha> <factor>: a mesh with <factor> times the starting mesh's cells in every direction, made by the generator itself (every wall point on the curve, no halving): the reference of STUDY_LOG section 6
isdefined(Main,:setup) || include("meshes.jl");isdefined(Main,:new_or_old) || include("nose.jl")
"The app's starting mesh with q times the cells: first cells, base cells and nose interval divided by q, growth to the power 1/q, kept rows times q. Returns blocks (refined by nothing), knobs, call, sources."
function direct(sec,al,q;flow=Dict{String,Any}())
    b,k,call,src=setup(sec,al;flow,old=false);M=k["PB_MESH"];L=k["PB_MESH_REMAP_LAW"];K=k["PB_MESH_REMAP_KEEP"];W=k["PB_MESH_WAKE_NEAR"]
    k=copy(k);k["PB_MESH"]=merge(M,(n_foil=q*M.n_foil,n_normal=q*M.n_normal,dn1=M.dn1/q,growth=max(M.growth^(1/q),q>2 ? 1.03 : 1.0),n_wake=q*M.n_wake));k["PB_MESH_LE_DS"]=call.le_ds/q
    k["PB_MESH_TE_BASE"]=q*k["PB_MESH_TE_BASE"];k["PB_MESH_TE_DS"]/=q;k["PB_MESH_REMAP_LAW"]=merge(L,(rows=q*L.rows,ratio=L.ratio^(1/q)));k["PB_MESH_REMAP_KEEP"]=merge(K,(n_keep=q*K.n_keep,n_blend=q*K.n_blend))
    k["PB_MESH_WAKE_NEAR"]=merge(W,(wake_near_ds=W.wake_near_ds/q,wake_near_growth=W.wake_near_growth^(1/q)));k["PB_MESH_LEVEL"]=0;k["PB_MESH_REFINE"]="midpoint"
    c=PBCav.mesh_call(k,src);d=PBCav.cblocks(PBCav.generate_v1(c);label="m");r=PBCav.remap_spec(k);(r===nothing ? d : PBCav.remap_columns(d,r).blocks),k,c,src
end
if abspath(PROGRAM_FILE)==@__FILE__
    q=parse(Int,ARGS[4]);al=parse(Float64,ARGS[3]);t=time();d,k,c,_=direct(ARGS[2],al,q);println(typeof(c)," ",c);@printf("built in %.1f s, wall cells %d, size %s, base cells %d\n",time()-t,d.NIF,size(d.X),d.NS);row("direct x$q",d)
    e=new_or_old(ARGS[2],al,"new",q==2 ? 1 : 2)[1];row("new level $(q==2 ? 1 : 2)",e)
end
