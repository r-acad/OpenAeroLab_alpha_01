# card.jl <repo> <private root>: S1 on the graphics card. A small case at 14 degrees is marched on the processor with the correction; then the turbulence terms of that one state are formed on both, and the limiter's
# constant, mu_t and the terms are compared. Published numbers (abrupt change) and a gradual change.
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));using Printf,KernelAbstractions
const SOLVER=joinpath(ARGS[1],"solvers","pbcav_s1030");const L_=AirfoilLowSpeedNative.load_native(SOLVER;gpu=true);const P=L_.native;using CUDA
const BASE=Dict("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>joinpath(SOLVER,"tools","naca0012_tmr_sharp_app1201.dat"),"PB_MESH"=>"64,40,1e-3,1.30,40,16","PB_MESH_TE_BASE"=>"0","PB_MARCH"=>"steady","PB_TURBULENCE"=>"sst","PB_SST_TU_INF"=>"0.01",
    "PB_SST_MUT_RATIO"=>"10","PB_RE"=>"6e6","PB_STEADY_TOL"=>"1e-6","PB_TURB_STEADY_TOL"=>"1e-7","PB_VORTEX"=>"point","PB_CPL_VISC_NONORTH"=>"jacobian","PB_TURB_OMEGA_BOUND"=>"0.2","PB_ALPHA"=>"14")
function parts(be,sep)
    k,src=P.read_knobs(merge(BASE,Dict("PB_SST_SEPARATION"=>sep)));b=P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k,src));label="card"));fs=P.FreeStream(;alpha=14.0)
    m=P.to_backend(be,P.build_faces(b;backend=CPU()));bc=P.freeair_bcset(m,fs;backend=be);cfg=P.freeair_config(k;backend=be);(;m,bc,cfg,fs,w=P.pbwork(m,bc,cfg),st=P.allocate_state(m;backend=be))
end
function compare(sep)
    c=parts(CPU(),sep);G=P.lifting_circulation(c.m,c.bc,c.cfg,c.fs;work=c.w);P.vortex_projection_start!(c.st,c.m,c.bc,c.cfg,c.fs,G;work=c.w)
    r=P.freeair_steady!(c.st,c.m,c.bc,c.cfg,c.fs;wall_cap=90.0,vortex=P.PointVortex(;relax=0.5,every=10,G),steady_tol=1e-6,turb_steady_tol=1e-7,work=c.w)
    g=parts(CUDABackend(),sep);for f in P.STATE_FIELDS;copyto!(getfield(g.st,f),Array(getfield(c.st,f)));end;for f in (:ub,:vb,:pb);copyto!(getfield(g.bc,f),Array(getfield(c.bc,f)));end
    P.turb_update!(c.w,c.m,c.st,c.bc,c.cfg);P.turb_update!(g.w,g.m,g.st,g.bc,g.cfg);T,U=c.w.turb,g.w.turb;a=Array(T.a1)
    @printf("%s: %s, lift %.6f; a1 below 0.31 in %d of %d cells; cells where the card has another a1: %d (largest difference %.2e)\n",sep,r.outcome,r.loads.CL,count(<(0.31),a),length(a),count(a.!=Array(U.a1)),maximum(abs.(a.-Array(U.a1))))
    for (n,x,y) in (("mu_t",P.lev(c.st.mut,1),P.lev(g.st.mut,1)),("P_k",T.Pk,U.Pk),("P_w",T.Pw,U.Pw),("n_x",T.wnx,U.wnx),("n_y",T.wny,U.wny));u,v=Array(x),Array(y);@printf("  %-5s largest relative difference %.2e\n",n,maximum(abs.(u.-v)./max.(abs.(u),1e-6*maximum(abs.(u)))));end
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"stall correction, card against processor");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("stall correction, card against processor"));Base.invokelatest(compare,"griffin2026");Base.invokelatest(compare,"0.275,-5e-4,0.4");finally;AirfoilGPULock.release!(H);end
