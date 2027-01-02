# run_option.jl : as run_grow.jl, but each level is a setting of the solver's own option PB_MESH_REMAP_ZONES (branch outer-rows, worktree mr1), written name=zones[/first cell] (m: none). Prints the app's mesh checks, steps and cells. PLAN.md, "After review F"
# env TOL (factor on the stopping limits), SET ("PB_X=a;PB_Y=b", with a name of its own in <case>)
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));using TOML,Printf,KernelAbstractions
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(joinpath(@__DIR__,"fine.toml"));using CUDA
const TOP=Dict("PB_MESH"=>"mesh","PB_MESH_LE_DS"=>"le_ds","PB_SST_TU_INF"=>"tu","PB_SST_MUT_RATIO"=>"mut_ratio","PB_DT"=>"dt","PB_MAX_STEPS"=>"max_steps","PB_N_OUTER_MAX"=>"n_outer_max","PB_VORTEX_EVERY"=>"vortex_every","PB_VORTEX_RELAX"=>"vortex_relax")
const SEC,NAME,AL,RE,NC,ST,LV=ARGS[3:9];const TOLF=parse(Float64,get(ENV,"TOL","1"));const WALL=parse(Float64,get(ENV,"WALL","1800"));const OUT=mkpath(joinpath(@__DIR__,"results",NAME))
const E0=merge(Dict{String,String}(k=>string(C[v]) for (k,v) in TOP),Dict{String,String}(k=>string(v) for (k,v) in C["knobs"]),
    Dict("PB_MESH_TE_BASE"=>"0","PB_TURBULENCE"=>"sst","PB_VORTEX"=>"point","PB_START"=>"kutta","PB_FOIL"=>SEC,"PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_CPL_AU"=>"mesh","PB_ALPHA"=>AL,"PB_RE"=>RE,"PB_SST_NCRIT"=>NC,
         "PB_STEADY_TOL"=>string(C["steady_tol"]*TOLF),"PB_TURB_STEADY_TOL"=>string(C["turb_steady_tol"]*TOLF)),ST=="-" ? Dict{String,String}() : Dict("PB_SST_LAMINAR"=>replace(ST,'/'=>',')),
    Dict{String,String}(String.(split(q,'=')) |> v->v[1]=>v[2] for q in split(get(ENV,"SET",""),';';keepempty=false)))
const STD=Dict("PB_MESH"=>"384,128,7e-6,1.18,80,96","PB_MESH_LE_DS"=>"2e-4","PB_MESH_REMAP"=>"common","PB_MESH_REMAP_LAW"=>"128,1.12,5")
"The lowest pressure of one side: a parabola through the lowest face and its neighbours, over the distance along the wall."
function lowest(s,cp);i=clamp(argmin(cp),2,length(cp)-1);a,b=s[i-1]-s[i],s[i+1]-s[i];u,v=cp[i-1]-cp[i],cp[i+1]-cp[i];k2=(u/a-v/b)/(a-b);k1=u/a-k2*a;t=k2>0 ? clamp(-k1/2k2,a,b) : 0.;cp[i]+k1*t+k2*t^2,i;end
function one(l)
    BE=CUDABackend();AirfoilLowSpeedNative.attach_graphs!(L_,CUDA);l,z=split(l*"=",'=')[1:2];z=split(replace(z,'+'=>',',':'=>';'),'/');e=startswith(l,"s") ? (d=merge(E0,STD);delete!(d,"PB_MESH_TE_DS");d) : copy(E0);isempty(z[1]) || (e["PB_MESH_REMAP_ZONES"]=z[1]);length(z)>1 && (e["PB_MESH"]=replace(e["PB_MESH"],"1e-6"=>z[2]))
    k,src=P.read_knobs(e);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);call=P.mesh_call(k,src);b=P.cblocks(P.generate_v1(call);label="m");b=P.freeair_blocks(P.remap_columns(b,P.remap_spec(k)).blocks);bad=[string(n) for (n,_,_,ok) in P.mesh_audit_gates(P.mesh_audit(P.build_faces(b;backend=CPU()))) if !ok]
println("MESH ",NAME," level ",l," rows ",b.NJ," cells ",b.NI*b.NJ," checks: ",isempty(bad) ? "all pass" : "FAILED "*join(bad," "));flush(stdout)
    m=P.to_backend(BE,P.build_faces(b;backend=CPU()));al=k["PB_ALPHA"];fs=P.FreeStream(;alpha=al);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE);st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg)
    G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G);tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);t0=time()
    q=P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;work=w,wall_cap=WALL*.4,tol...);println(P.coarse_start_line(q));r=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=WALL,vortex=pv,work=w,tol...)
    d=P.surface_distribution(r.lw,m,fs);f=joinpath(OUT,l);P.write_surface_csv(f*".surface.csv",d);L=readlines(f*".surface.csv");H=split(L[1],',');col(n)=(j=findfirst(==(n),H);[parse(Float64,split(x,',')[j]) for x in L[2:end]])
    x,cp,ds=col("x"),col("Cp"),col("ds");s=cumsum(ds).-ds./2;n=b.NIF÷2;lo,il=lowest(s[1:n],cp[1:n]);up,iu=lowest(s[n+1:end],cp[n+1:end]);tr=w.turb.tr===nothing ? (NaN,NaN) : P.transition_stations(w.turb.tr)
    open(io->(println(io,"step,steady,k,w,vortex,CL,CD");for h in r.hist;println(io,join((h.step,h.steady,h.steady_k,h.steady_w,h.Gamma_defect,h.CL,h.CD),','));end),f*".history.csv","w")
    g=r.hist[max(1,ceil(Int,.9length(r.hist))):end];sp(z)=(v=[getfield(h,z) for h in g];maximum(v)-minimum(v))
    @printf("CASE %s level %s cells %d %-10s %4d steps %6.0f s  CL %.8f CD %.9f CDp %.9f CDf %.9f CM %.8f  cpmin_up %.6f at %.4f cpmin_lo %.6f at %.4f  tr %.6f/%.6f  last tenth CL %.1e CD %.1e\n",NAME,l,b.NI*b.NJ,r.outcome,r.nstep,time()-t0,r.loads.CL,r.loads.CD,r.loads.CDp,r.loads.CDf,r.loads.CM,up,x[n+iu],lo,x[il],tr...,sp(:CL),sp(:CD))
    w.turb.tr===nothing || println("  ",P.transition_line(w.turb.tr));flush(stdout)
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"mesh family "*NAME);try;AirfoilGPULock.gate_wait(()->P.gpu_gate("mesh family"))
    for l in split(LV,',');try;Base.invokelatest(one,l);catch e;println("CASE ",NAME," level ",l," FAILED ",first(sprint(showerror,e),900));flush(stdout);end;GC.gc();CUDA.reclaim();end
finally;AirfoilGPULock.release!(H);end
