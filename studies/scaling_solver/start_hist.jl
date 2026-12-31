# The first steps of the lifting start on a small mesh, on the processor: iterations, time step, refusals and their reasons.
#   start_hist.jl <repo> <input.toml> <foil> <level> <alpha> <steps> [name=value,...]   (settings of the steady mode, au, eta)
using TOML,Printf
include(joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav","PBCav.jl"));const P=PBCav;const C=TOML.parsefile(ARGS[2])
const E=merge(Dict{String,String}(k=>string(v) for (k,v) in C["knobs"]),Dict("PB_FOIL"=>ARGS[3],"PB_MESH_LEVEL"=>ARGS[4],"PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_ALPHA"=>ARGS[5],"PB_RE"=>"3e6","PB_BACKEND"=>"cpu","PB_CPU_LAUNCH"=>"balanced","PB_LINE_SOLVER"=>"thomas","PB_SPEED"=>"off"))
# the march from its own source with a relative goal of the coupled solve (ETA; the solver's: 1e-10, in effect the absolute one alone)
const ETA=Ref(1e-10)
let s=replace(read(joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav","steady_march.jl"),String),"\r\n"=>"\n"),i=first(findfirst("function _freeair_steady!(",s)),j=last(findnext("\nend\n",s,i)),f=s[i:j]
    count("cpl_eta=1e-10",f)==1 || error("the march has changed");@eval P const _ETA=$(ETA);include_string(P,replace(f,"cpl_eta=1e-10"=>"cpl_eta=_ETA[]"),"_freeair_steady! with a relative goal")
end
function main()
    k,src=P.read_knobs(E);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(P.subdivide(b,k["PB_MESH_LEVEL"]));plan=nothing
    haskey(E,"PB_BAFFLE") && ((b,plan)=P.apply_baffle(b,k));m=P.build_faces(b;backend=P.CPU(),baffle=plan);al=parse(Float64,ARGS[5]);fs=P.FreeStream(;alpha=al);bc=P.freeair_bcset(m,fs);cfg=P.freeair_config(k)
    for v in split(length(ARGS)>6 ? ARGS[7] : "std",',')
        kv=[Symbol(split(s,'=')[1])=>parse(Float64,split(s,'=')[2]) for s in split(v,';') if occursin('=',s)];T=Dict(zip(fieldnames(P.SteadyOptions),fieldtypes(P.SteadyOptions)));o=P.SteadyOptions(;(a=>T[a](x) for (a,x) in kv if !(a in (:au,:eta)))...);ETA[]=(g=[x for (a,x) in kv if a===:eta];isempty(g) ? 1e-10 : g[1])
        c=(g=[x for (a,x) in kv if a===:au];isempty(g) ? cfg : P.with_config(cfg;cpl_au=g[1]));st=P.allocate_state(m);w=P.pbwork(m,bc,c);G=P.lifting_circulation(m,bc,c,fs;work=w);P.vortex_projection_start!(st,m,bc,c,fs,G;work=w)
        last=Ref(0);L=String[];n=parse(Int,ARGS[6]);on(s,r,l)=(nr=sum(values(l.rejections);init=0);push!(L,@sprintf("%d:%d%s ec%.2g",length(L)+1,r.linear_its,nr>last[] ? "(after $(nr-last[]) refused)" : "",r.ec));last[]=nr)
        r=P.freeair_steady!(st,m,bc,c,fs;opt=o,wall_cap=170.0,vortex=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G),work=w,max_steps=n,on_step=on,steady_tol=1e-6,turb_steady_tol=1e-7)
        @printf("%s: %d cells, %d steps, %d iterations, %.0f s, refusals %s, residual %.2e CL %.4f\n  %s\n",v,m.nc,r.nstep,r.steady.krylov,r.wall,r.tally,r.hist[end].steady,r.loads.CL,join(L," "));flush(stdout)
    end
end
main()
