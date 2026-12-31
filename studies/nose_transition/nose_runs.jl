# Does a laminar nose explain the drag excess at high lift? Whole steady runs of the sharp NACA 0012 (Re 6e6, Ladson's tunnel) with the production of k and
# mu_t set to zero near the wall ahead of a chosen point on each side ("xu/xl", chords; "0/0": turbulent everywhere, the solver as it is). An experiment on the
# loaded copy of the solver, no option of it: turb_update! is evaluated again from its own source with two more lines.
#   nose_runs.jl <repo> <private root> <input.toml> <foil> <mesh level> <alpha> <Re> <xu/xl or alpha:xu/xl,...> [wall cap of a run, s]
# A station beyond 0.9 chord (24 Dec 2026) is put at 0.9: a surface laminar to the trailing edge separates there in the model and the run does not settle (10.18 deg, Re 5.97e6).
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));const T0=time()
using TOML,Printf,KernelAbstractions
const S=joinpath(ARGS[1],"solvers","pbcav_s1030");const L_=AirfoilLowSpeedNative.load_native(S;gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
const CAP=length(ARGS)>8 ? parse(Float64,ARGS[9]) : 300.0;const ZONE=Ref((0.0,0.0));const MASK=IdDict{Any,Any}()
# the sharp section's worker input (lowspeed_worker.jl) names some settings outside its knobs
const TOP=Dict("PB_MESH"=>"mesh","PB_MESH_LE_DS"=>"le_ds","PB_SST_TU_INF"=>"tu","PB_SST_MUT_RATIO"=>"mut_ratio","PB_DT"=>"dt","PB_STEADY_TOL"=>"steady_tol","PB_TURB_STEADY_TOL"=>"turb_steady_tol","PB_MAX_STEPS"=>"max_steps","PB_N_OUTER_MAX"=>"n_outer_max","PB_VORTEX_EVERY"=>"vortex_every","PB_VORTEX_RELAX"=>"vortex_relax")
const E=merge(Dict{String,String}(k=>string(C[v]) for (k,v) in TOP if haskey(C,v)),haskey(C,"mesh") ? Dict("PB_MESH_TE_BASE"=>"0","PB_TURBULENCE"=>"sst","PB_VORTEX"=>"point","PB_START"=>"kutta") : Dict{String,String}(),Dict{String,String}(k=>string(v) for (k,v) in C["knobs"]),parse(Int,ARGS[5])>0 ? Dict("PB_MESH_LEVEL"=>ARGS[5]) : Dict{String,String}(),Dict("PB_FOIL"=>ARGS[4],"PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_RE"=>ARGS[7],"PB_LINE_SOLVER"=>"pcr_split"))
say(t)=(println(@sprintf("[%6.1f s] ",time()-T0),t);flush(stdout))
"1 where the flow may be turbulent, 0 near the wall ahead of the chosen points (mesh in body axes, nose at the origin)."
nose_mask(T,m)=get!(MASK,T) do
    x,y,d=Array(m.xc),Array(m.yc),Array(T.wdist);xu,xl=ZONE[];v=[d[c]<0.02 && x[c]<(y[c]>0 ? xu : xl) ? 0.0 : 1.0 for c in 1:m.nc];a=similar(T.Pk);copyto!(a,v);a
end
let s=replace(read(joinpath(S,"src","pbcav","assemble_komega.jl"),String),"\r\n"=>"\n"),i=first(findfirst("function turb_update!(",s)),j=last(findnext("\nend\n",s,i)),f=s[i:j]
    old="             cfg.rho_l, w.gux, w.guy, w.gvx, w.gvy, T.gkx, T.gky, T.gwx, T.gwy, T.nu)\n";count(old,f)==1 || error("turb_update! has changed")
    @eval P const _NOSE=$(nose_mask);@eval P const _NOSE_ON=$(ZONE)
    include_string(P,replace(f,old=>old*"    if _NOSE_ON[]!=(0.0,0.0);pb_sync(be);M=_NOSE(T,m);T.Pk.*=M;mut.*=M;end\n"),"turb_update! with a laminar nose")
end
function run_one(al,zone)
    BE=CUDABackend();AirfoilLowSpeedNative.attach_graphs!(L_,CUDA);empty!(MASK);ZONE[]=zone;e=merge(E,Dict("PB_ALPHA"=>string(al)));k,src=P.read_knobs(e);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k)
    q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(k["PB_MESH_LEVEL"]>0 ? P.subdivide(b,k["PB_MESH_LEVEL"]) : b);m=P.to_backend(BE,P.build_faces(b;backend=CPU()));fs=P.FreeStream(;alpha=al);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE)
    st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G)
    tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);q=P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;work=w,wall_cap=CAP,tol...);r=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=CAP,vortex=pv,work=w,tol...)
    M=ZONE[]==(0.0,0.0) ? 0 : count(==(0.0),Array(nose_mask(w.turb,m)));x=Array(m.xc);y=Array(m.yc);d=Array(w.turb.wdist);mt=Array(P.lev(st.mut,1));nu=Array(w.turb.nu isa Number ? [w.turb.nu] : w.turb.nu)[1]
    # where the boundary layer on the upper side first carries an eddy viscosity above ten times the molecular one (0.02 c from the wall at most; the free stream's ratio is not counted: d < 0.002)
    on=[x[c] for c in 1:m.nc if y[c]>0 && d[c]<0.002 && mt[c]>20nu*cfg.rho_l && 0<=x[c]<=1]
    @printf("alpha %4.1f nose %-12s %-10s %4d steps %6.1f s  CL %.6f CD %.6f CDp %.6f CDf %.6f  cells %d, laminar %d; mu_t > 20 mu near the wall from x %.4f\n",al,join(zone,'/'),r.outcome,r.nstep,r.wall,r.loads.CL,r.loads.CD,r.loads.CDp,r.loads.CDf,m.nc,M,isempty(on) ? NaN : minimum(on));flush(stdout)
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"laminar nose at high lift");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("laminar nose"))
    for a in split(ARGS[6],','),q in split(ARGS[8],',');v=split(q,':');length(v)==2 && a!=split(ARGS[6],',')[1] && continue              # "alpha:xu/xl" names its own angle
        Base.invokelatest(run_one,parse(Float64,length(v)==2 ? v[1] : a),Tuple(min.(0.9,parse.(Float64,split(v[end],'/')))));end
finally;AirfoilGPULock.release!(H);end
