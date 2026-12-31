# Where a linear iteration's time goes, and how iterations grow with the mesh (sharp NACA 0012, 4 degrees, GPU).
#   iteration_cost.jl <repo> <private root with the compiled GPU variant> <input.toml> <foil.dat> <level: -1 coarsened, 0, 1 refined> <steady 0|1> <line solvers, comma separated>
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"))   # the shared lock, whatever the private root
ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src");include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"))
using TOML,Printf,KernelAbstractions,Profile
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
const E=merge(Dict{String,String}("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>abspath(ARGS[4]),"PB_MESH"=>C["mesh"],"PB_MESH_LE_DS"=>string(C["le_ds"]),"PB_MESH_TE_BASE"=>"0","PB_TURBULENCE"=>"sst",
    "PB_SST_TU_INF"=>string(C["tu"]),"PB_SST_MUT_RATIO"=>string(C["mut_ratio"]),"PB_DT"=>string(C["dt"]),"PB_STEADY_TOL"=>string(C["steady_tol"]),"PB_TURB_STEADY_TOL"=>string(C["turb_steady_tol"]),
    "PB_N_OUTER_MAX"=>string(C["n_outer_max"]),"PB_VORTEX"=>"point","PB_VORTEX_EVERY"=>string(C["vortex_every"]),"PB_VORTEX_RELAX"=>string(C["vortex_relax"]),"PB_START"=>"kutta","PB_RE"=>string(C["reynolds"]),"PB_ALPHA"=>"4"),
    Dict{String,String}(C["knobs"]))
"Milliseconds per call, after a warm-up, with the GPU's queue emptied at both ends."
function ms(f,n=150);for _ in 1:5;f();end;CUDA.synchronize();t=time_ns();for _ in 1:n;f();end;CUDA.synchronize();(time_ns()-t)/1e6/n;end
"The share of the samples of this thread in which one of the named functions is on the stack (the innermost of them counts)."
function shares(names)
    d=Profile.fetch(include_meta=false);lk=Profile.getdict(d);n=Dict{String,Int}();tot=0;hit="";done=false
    for ip in d
        if ip==0;hit=="" || (tot+=1;n[hit]=get(n,hit,0)+1);hit="";continue;end
        hit in ("","(other)") || continue
        for fr in lk[ip];s=string(fr.func);s in names && (hit=s;break);(s=="_freeair_steady!" && hit=="") && (hit="(other)");end
    end
    tot,sort(collect(n);by=x->-x[2])
end
function case(level,solver)
    BE=CUDABackend();k,src=P.read_knobs(merge(E,Dict("PB_LINE_SOLVER"=>solver)));P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="pbcav");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks)
    b=P.freeair_blocks(b);level<0 ? (b=P.coarsen_blocks(b)[1]) : (b=P.subdivide(b,level));m=P.to_backend(BE,P.build_faces(b;backend=CPU()));AirfoilLowSpeedNative.attach_graphs!(L_,CUDA)
    fs=P.FreeStream(;alpha=4.0);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE);st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);G=P.kutta_circulation(m,bc,cfg,fs;work=w)[1]
    P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G);tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"])
    P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;work=w,wall_cap=300.0,tol...);full=ARGS[6]=="1"
    P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=420.0,vortex=pv,max_steps=6,work=w,tol...)              # everything compiled
    Profile.clear();Profile.init(n=10^7,delay=0.002)
    r=@profile P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=420.0,vortex=pv,max_steps=full ? 1000 : 40,work=w,tol...)
    tot,sh=shares(split("_cpl_fgmres! cpl_freeze! mg_update! mg_refresh! assemble_momentum! assemble_pressure! rhie_chow_flux! transport_mass! turbulence_step! komega_step! _komega_step_update! solve_komega! assemble_komega! eddy_viscosity! mut_update! steady_residual loads_gradients! pressure_gradients! _anderson_push! _anderson_apply! _steady_snapshot set_farfield! save_level! restore_level! surface_loads freeair_loads coupled_outer! commit! step_coupled! _record!"))
    println("   a step's time by function: ",join((@sprintf("%s %.0f%%",a,100b/tot) for (a,b) in sh),", "))
    cw=w.cpl;let j=20;t=ms(()->P._cpl_cgs2!(cw,view(cw.Vb,:,j+1),j,BE),60);@printf("   orthogonalisation against %d vectors %.2f ms\n",j,t);end
    @printf("%s, level %d, %d cells: %s after %d steps, %d linear iterations (%.0f a step), %.1f s, %.2f ms an iteration in all\n",cfg.line_solver,level,m.nc,r.outcome,r.nstep,r.steady.krylov,r.steady.krylov/r.nstep,r.wall,1000r.wall/r.steady.krylov)
    x=copy(cw.dx);z=similar(x);copyto!(cw.T2,cw.R);h=w.mg;F=similar(cw.rc2);nc=m.nc;zp=similar(cw.rc2);copyto!(F,view(cw.R,2nc+1:3nc));opt=P.with_config(cfg)
    gs=P._w7(cw)[:graphs];gt(k)=(g=only([v for (q,v) in gs if q[1]===k]);ms(()->CUDA.launch(g)));graph=(gt(:J),gt(:M))
    y=similar(cw.Y);plain=(ms(()->P._cpl_apply_body!(y,x,cw,w,m,bc,cfg),60),ms(()->P._cpl_precond_body!(z,cw.T2,cw,w,m,bc,cfg),60))
    sweep(fam)=ms(()->P.line_gs_sweep!(zp,cw.Pu,m,fam,w.rw,w.zw,cfg.line_solver;backend=BE),60);n0=h.launches[];P.mg_vcycle!(zp,h,F);nl=h.launches[]-n0
    @printf("   recorded launches: matrix %.2f ms, preconditioner %.2f ms | plain launches: matrix %.2f, preconditioner %.2f, of it pressure cycle %.2f (%d launches), one sweep of the wall-normal lines %.2f (%d colours), of the lines along the wall %.2f (%d colours); sweeps %d\n",
        graph...,plain...,ms(()->P.mg_vcycle!(zp,h,F),60),nl,sweep(w.fj),length(w.fj.colours),sweep(w.fi),length(w.fi.colours),cfg.cpl_sweeps)
    @printf("   a copy of 3 fields %.3f ms; an empty launch %.4f ms\n",ms(()->copyto!(z,x)),(o=CUDA.zeros(1);ms(()->P._launch!(P._k_cpl_scale!,BE,1,view(z,1:1),1.0))));flush(stdout)
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"cost of a linear iteration");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("iteration cost"));for l in split(ARGS[5],','),s in split(ARGS[7],',');Base.invokelatest(case,parse(Int,l),s);end;finally;AirfoilGPULock.release!(H);end
