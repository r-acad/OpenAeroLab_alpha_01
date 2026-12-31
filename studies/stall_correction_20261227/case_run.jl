# case_run.jl: judge_run.jl of the design study (27 December), which also writes the correction's numbers into every result file
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));const T0=time();using TOML,Printf,KernelAbstractions
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
const TOP=Dict("PB_MESH"=>"mesh","PB_MESH_LE_DS"=>"le_ds","PB_SST_TU_INF"=>"tu","PB_SST_MUT_RATIO"=>"mut_ratio","PB_DT"=>"dt","PB_STEADY_TOL"=>"steady_tol","PB_TURB_STEADY_TOL"=>"turb_steady_tol","PB_MAX_STEPS"=>"max_steps","PB_N_OUTER_MAX"=>"n_outer_max","PB_VORTEX_EVERY"=>"vortex_every","PB_VORTEX_RELAX"=>"vortex_relax")
const E=merge(Dict{String,String}(k=>string(C[v]) for (k,v) in TOP if haskey(C,v)),Dict("PB_MESH_TE_BASE"=>"0","PB_TURBULENCE"=>"sst","PB_VORTEX"=>"point","PB_START"=>"kutta"),Dict{String,String}(k=>string(v) for (k,v) in C["knobs"]),Dict("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_CPL_AU"=>"mesh"))
function run_one(c)
    BE=CUDABackend();AirfoilLowSpeedNative.attach_graphs!(L_,CUDA);e=merge(E,Dict("PB_ALPHA"=>c["alpha"],"PB_RE"=>c["re"],"PB_SST_NCRIT"=>c["ncrit"],"PB_FOIL"=>c["foil"]),haskey(c,"trip") ? Dict("PB_SST_LAMINAR"=>c["trip"]) : Dict{String,String}())
    k,src=P.read_knobs(e);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(b)
    m=P.to_backend(BE,P.build_faces(b;backend=CPU()));al=k["PB_ALPHA"];fs=P.FreeStream(;alpha=al);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE)
    st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G)
    tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);t0=time();q=P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;work=w,wall_cap=parse(Float64,get(ENV,"TR_WALL","150"))*0.4,tol...);println(P.coarse_start_line(q));w.turb.tr===nothing || println("  start ",P.transition_line(w.turb.tr))
    way=NTuple{3,Float64}[];on=(s,r,l)->(t=w.turb.tr;t===nothing || (isempty(way) || way[end][2:3]!=P.transition_stations(t)) && push!(way,(Float64(r.step),P.transition_stations(t)...)))
    r=P.freeair_steady!(st,m,bc,cfg,fs;opt=haskey(ENV,"TR_STALL") ? P.SteadyOptions(;anderson_stall=parse(Int,ENV["TR_STALL"])) : P.SteadyOptions(),wall_cap=parse(Float64,get(ENV,"TR_WALL","150")),vortex=pv,work=w,on_step=on,tol...)
    @printf("CASE alpha %9.6f Re %s ncrit %s%s %-10s %4d steps %6.1f s  CL %.6f CD %.6f CDp %.6f CDf %.6f CM %.6f  restarts %d resets %d\n",al,c["re"],c["ncrit"],haskey(c,"trip") ? " turbulent" : "",r.outcome,r.nstep,time()-t0,r.loads.CL,r.loads.CD,r.loads.CDp,r.loads.CDf,r.loads.CM,r.steady.restarts,r.steady.resets)
    w.turb.tr===nothing || (println("  ",P.transition_line(w.turb.tr));println("  way ",join([@sprintf("%d:%.4f/%.4f",x...) for x in way],' ')))
    f=c["out"];P.write_surface_csv(f*".surface.csv",P.surface_distribution(r.lw,m,fs));open(io->(println(io,"step,steady,k,w,vortex,CL,CD");for h in r.hist;println(io,join((h.step,h.steady,h.steady_k,h.steady_w,h.Gamma_defect,h.CL,h.CD),','));end),f*".history.csv","w")
d=Dict{String,Any}("outcome"=>string(r.outcome),"alpha"=>Float64(al),"cl"=>r.loads.CL,"cd"=>r.loads.CD,"cdp"=>r.loads.CDp,"cdf"=>r.loads.CDf,"cm"=>r.loads.CM,"steps"=>r.nstep,"seconds"=>time()-t0,"foil"=>basename(c["foil"]),"re"=>c["re"],"ncrit"=>c["ncrit"],"trip"=>get(c,"trip",""),"sst_separation"=>collect(cfg.sst_separation))
w.turb.tr===nothing || (d["transition"]=P.transition_record(w.turb.tr));open(io->TOML.print(io,d),f*".part","w");mv(f*".part",f;force=true)
    flush(stdout)
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"stall correction");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("stall correction"));@printf("[%.1f s] start\n",time()-T0)
    for c in TOML.parsefile(ARGS[4])["case"];try;Base.invokelatest(run_one,c);catch e;(e isa CUDA.CuError || e isa CUDA.OutOfGPUMemoryError || occursin("CUDA",string(typeof(e)))) && rethrow();println("CASE ",c["foil"]," ",c["alpha"]," FAILED ",first(sprint(showerror,e),900));flush(stdout);end;end
finally;AirfoilGPULock.release!(H);end
