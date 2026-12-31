# Stage A: one frozen (u,v,p) system per step size, solved with every registered setting.
#   julia probe.jl smoke            software check on the app's 3,840-cell smoke mesh, no HL1 field
#   julia probe.jl run <digest> [probe_r2]     the registered probe on HL1's sealed checkpoints, outputs in probe/ (relaunch probe_r2/)
# Everything numerical is the installed snapshot's own code. This file only builds its inputs as the worker does, repeats
# pimple_step!'s prologue and coupled_outer!'s first pass up to cpl_freeze!, and times cpl_fgmres!.
include("common.jl")
const MODE=ARGS[1]
MODE in ("smoke","run") || error("mode")
# The smoke run writes the same files to a temporary folder.
const OUTDIR=if MODE=="run"
    name=get(ARGS,3,"probe");name in ("probe","probe_r2") || error("output name")
    check_registered(ARGS[2]);check_sealed();relaunch_logged(name)
    mkdir(here2(name))
else
    mktempdir()
end
using Serialization,Printf,KernelAbstractions
const SNAP=normpath(TOML.parsefile(hl1("dense.toml"))["snapshot"])
filter!(p->p!="@v#.#",LOAD_PATH)
include(joinpath(LABSRC,"lowspeed_native_loader.jl"))
const NL=AirfoilLowSpeedNative.load_native(SNAP)
const P=NL.native
println("native source ",NL.provenance.native_sha256,", host bundle ",NL.provenance.bundle_sha256);flush(stdout)

"The worker's environment dictionary for a configuration table."
function knobset(c,extra=Dict{String,String}())
    e=Dict{String,String}("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>c["foil"],"PB_MESH"=>c["mesh"],
        "PB_MESH_LE_DS"=>string(c["le_ds"]),"PB_MESH_TE_BASE"=>"0","PB_TURBULENCE"=>"sst",
        "PB_SST_TU_INF"=>string(c["tu"]),"PB_SST_MUT_RATIO"=>string(c["mut_ratio"]),"PB_DT"=>string(c["dt"]),
        "PB_STEADY_TOL"=>string(c["steady_tol"]),"PB_TURB_STEADY_TOL"=>string(c["turb_steady_tol"]),
        "PB_MAX_STEPS"=>string(c["max_steps"]),"PB_WALL_CAP"=>string(c["wall_cap"]),
        "PB_N_OUTER_MAX"=>string(c["n_outer_max"]),"PB_VORTEX"=>"point","PB_VORTEX_EVERY"=>string(c["vortex_every"]),
        "PB_VORTEX_RELAX"=>string(c["vortex_relax"]),"PB_START"=>"kutta","PB_RE"=>string(c["reynolds"]),
        "PB_ALPHA"=>string(c["alpha"]))
    for (k,v) in c["knobs"];haskey(e,k) && error("knob $k");e[k]=String(v);end
    merge!(e,extra)
    k,src=P.read_knobs(e)
    P.apply_speed_auto!(k,src)
    P.pb_cpu_launch!(k["PB_CPU_LAUNCH"])
    k,src
end
function meshof(c,receipt)
    k,src=knobset(c)
    gen=P.generate_v1(P.mesh_call(k,src))
    b=P.cblocks(gen;label="pbcav")
    spec=P.remap_spec(k)
    if spec!==nothing
        r=P.remap_columns(b,spec);line=P.remap_receipt_line(r);b=r.blocks
        receipt===nothing || any(==(line),readlines(receipt)) || error("the remap receipt is not the one HL1 printed")
        println(receipt===nothing ? "remap done" : "remap receipt equals HL1's line in "*basename(receipt))
    end
    b=P.freeair_blocks(P.subdivide(b,k["PB_MESH_LEVEL"]))
    b,P.build_faces(b;backend=CPU())
end
const CONF=if MODE=="run"
    Dict(n=>TOML.parsefile(hl1(n*".toml")) for n in ("dense","lab"))
else
    Dict("smoke"=>smokeconf())
end
const HOST=Dict(n=>meshof(CONF[n],MODE=="run" ? hl1(n*".out") : nothing) for n in keys(CONF))
flush(stdout)

include(joinpath(LABSRC,"gpu_lock.jl"))
const LOCK=AirfoilGPULock.acquire!("HL2 coupled_controls probe $MODE")
AirfoilGPULock.gate_wait(()->P.gpu_gate("HL2 probe"))
using CUDA
CUDA.functional() || error("no functional GPU")
P.pb_graph_backend!(f->CUDA.capture(f),CUDA.instantiate,CUDA.launch)
const BE=CUDA.CUDABackend()
println("GPU ",CUDA.name(CUDA.device()),", CUDA.jl ",pkgversion(CUDA));flush(stdout)

"The worker's warm start: every saved field at every level, the saved step, step counter 0, the far field at `alpha`."
function loadstate!(st,m,saved,alpha)
    for f in P.STATE_FIELDS
        d=saved[string(f)]
        size(d)==size(getfield(st,f)) || error("size of $f")
        copyto!(getfield(st,f),d)
    end
    st.t=0.0;st.nstep=0;st.dt_prev=saved["dt_prev"]
    fs=P.FreeStream(;alpha)
    bc=P.freeair_bcset(m,fs;backend=BE)
    P.set_farfield!(bc,m,fs,saved["gamma"];backend=BE)
    bc
end
"pimple_step!'s prologue and coupled_outer!'s first pass, statement for statement, up to the frozen linear system."
function firstsystem!(st,m,bc,w,cfg)
    be=cfg.backend;t_new=st.t+st.dt
    P._step_start!(st,cfg)
    P._launch!(P._k_theta!,be,m.nc,w.theta,P.lev(st.rho,2),cfg.rho_l)
    theta=P.pb_maxabs(w.theta;backend=be)
    w.tbar=P.theta_drive_mean(w,m,bc,cfg)
    P.check_turbulence_config(cfg);P.check_turbulence_state(st,m,w,cfg);P.turb_step_reset!(w.turb)
    P.check_coupled_config(cfg)
    cw=w.cpl===nothing ? (w.cpl=P.CoupledWork(m,w,cfg)) : w.cpl
    P.turb_update!(w,m,st,bc,cfg;level=P.frozen_mut_level(cfg,false)) || error("turbulence update")
    mom=P.assemble_momentum!(w,m,st,bc,cfg,t_new)
    P.cpl_freeze!(cw,w,m,st,bc,cfg,t_new,true)
    cw,mom,theta
end
config(c,s,maxit)=P.freeair_config(first(knobset(c,merge(knobs_of(s),Dict("PB_CPL_MAXIT"=>string(maxit)))));backend=BE)
"Capture the graphs with a one-iteration solve, then solve twice: equal iterations required, the shorter time kept."
function solve!(cw,w,m,bc,cfg,cfg1)
    P.cpl_fgmres!(cw,w,m,bc,cfg1)
    CUDA.synchronize()
    t1=@elapsed (a=P.cpl_fgmres!(cw,w,m,bc,cfg))
    t2=@elapsed (r=P.cpl_fgmres!(cw,w,m,bc,cfg))
    a.iters==r.iters && a.rest==r.rest || error("CONTROL FAILED: two solves of one system differ, $(a.iters) and $(r.iters) iterations")
    r,min(t1,t2)
end
const ROWS=NamedTuple[]
const RREF=Dict{Tuple{String,Float64},Vector{Float64}}()
function run_setting(case,m,saved,alpha,dts,s;maxit=300,control=true,record=true)
    c=CONF[case];cfg=config(c,s,maxit);cfg1=config(c,s,1)
    st=P.allocate_state(m;backend=BE)
    for dt in dts
        # Every system has its own bc, work space, hierarchy and captured graphs. The solver keys a graph by its hierarchy's object
        # identity, which can repeat after one is freed, and not by bc, so neither is ever replaced under an existing work space.
        bc=loadstate!(st,m,saved,alpha);st.dt=dt;w=P.pbwork(m,bc,cfg)
        P.with_speed_modes(cfg) do
            cw,mom,theta=firstsystem!(st,m,bc,w,cfg)
            R=Array(cw.R);ref=get!(()->R,RREF,(case,dt))
            rdiff=maximum(abs,R.-ref)/maximum(abs,ref)
            rdiff<=1e-12 || error("CONTROL FAILED: right side of $(label(s)) at dt $dt differs by $rdiff")
            r,sec=solve!(cw,w,m,bc,cfg,cfg1)
            record || return println("warm-up solve discarded (compilation), ",r.iters," iterations")
            push!(ROWS,(;case,dt,setting=s,cap=maxit,iters=r.iters,converged=r.converged,r0=r.r0,rest=r.rest,
                        goal=max(cfg.cpl_eta*r.r0,cfg.cpl_abs),seconds=sec,mom,rdiff,control))
            @printf("%-6s dt %-9.4g %-18s cap %4d its %4d %-5s r0 %.4e rest %.4e (goal %.4e) %.3f s, %.2f ms/it, R diff %.1e\n",case,dt,
                    label(s),maxit,r.iters,r.converged,r.r0,r.rest,last(ROWS).goal,sec,1e3sec/max(r.iters,1),rdiff)
        end
        flush(stdout);w=nothing;bc=nothing;GC.gc(true);CUDA.reclaim()
    end
end

const STEPS=NamedTuple[]
"Write the frozen solves so far; called before any real step, so that a failure there loses nothing."
function savetable()
    open(joinpath(OUTDIR,"probe.csv"),"w") do io
        println(io,"case,dt,au,restart,sweeps,vcycles,control,cap,iterations,converged,r0,residual,goal,seconds,momentum_residual,rhs_difference")
        for r in ROWS
            println(io,join((r.case,r.dt,r.setting...,r.control,r.cap,r.iters,r.converged,r.r0,r.rest,r.goal,r.seconds,r.mom,r.rdiff),","))
        end
    end
end
"Append the newest real step."
function savestep()
    f=joinpath(OUTDIR,"steps.csv");new=!isfile(f);r=last(STEPS)
    open(f,"a") do io
        new && println(io,"case,dt,au,restart,sweeps,vcycles,linear_ok,accepted,reason,solves,iterations,seconds,first_solve_matches")
        println(io,join((r.case,r.dt,r.setting...,r.linear_ok,r.accepted,r.reason,r.solves,r.its,r.seconds,r.same),","))
    end
end
"""One real pimple_step! from the saved field, in a new work space. CONTROL: its first solve must reproduce the frozen system's
solve with the same setting. Returns true when no linear solve of the step failed (another rejection reason is recorded)."""
function realstep(case,m,saved,alpha,dt,s)
    i=findfirst(r->r.case==case && r.dt==dt && r.setting==s,STEPS)
    i===nothing || return STEPS[i].linear_ok
    cfg=config(CONF[case],s,300);st=P.allocate_state(m;backend=BE)
    bc=loadstate!(st,m,saved,alpha);st.dt=dt;w=P.pbwork(m,bc,cfg)
    sec=@elapsed ((ok,reason,info)=P.pimple_step!(st,m,bc,w,cfg))
    q=first(r for r in ROWS if r.case==case && r.dt==dt && r.setting==s && r.cap==300)
    same=info.fcg[1]==q.iters && abs(info.linres[1]/q.rest-1)<=1e-6
    push!(STEPS,(;case,dt,setting=s,linear_ok=reason!==:linear_failed,accepted=ok,reason,solves=info.outer,its=join(info.fcg,' '),seconds=sec,same))
    savestep()
    @printf("STEP %-6s dt %-9.4g %-18s %s, %d solves, iterations %s, %.2f s; CONTROL first solve %s\n",case,dt,label(s),reason,info.outer,
            string(info.fcg),sec,same ? "PASS" : "FAIL")
    same || error("CONTROL FAILED: the probe does not reproduce the solver's first solve")
    flush(stdout);w=nothing;st=nothing;bc=nothing;GC.gc(true);CUDA.reclaim()
    STEPS[end].linear_ok
end
"The choice by the rule. CONTROL: the rule applied to the written tables gives the same candidate."
function report(main,guard,step)
    base=first(SETTINGS)
    tot(s,k)=sum(r.seconds for r in ROWS if r.control && r.case==k && r.setting==s)
    for s in SETTINGS
        @printf("%-18s time against the baseline: %s %.2f, %s %.2f\n",label(s),main,tot(s,main)/tot(base,main),guard,tot(s,guard)/tot(base,guard))
    end
    c,msg,ranking=choose([r for r in ROWS if r.control],step;main,guard)
    choose_from(OUTDIR;main,guard)==(c,msg,ranking) || error("CONTROL FAILED: the written tables give another choice")
    c===nothing || save_candidate(OUTDIR,c)
    foreach(r->println("RANK ",label(r.setting)," at ",r.dt,": real step ",r.ok ? "without" : "with"," a linear failure"),ranking)
    println("\nCANDIDATE ",c===nothing ? "none" : label(c)," (",msg,")")
end
"All frozen solves of a case: a discarded warm-up on every size, then every setting twice, the second time in reverse order."
function allsettings(case,m,saved,alpha,dts)
    run_setting(case,m,saved,alpha,dts,first(SETTINGS);record=false)
    for s in SETTINGS;run_setting(case,m,saved,alpha,dts,s);end
    foreach(s->secondpass(case,m,saved,alpha,dts,s),reverse(SETTINGS))
end
"""CONTROL: a setting's systems solved again later, in new work spaces, give the same iterations and residuals. The shorter time
of the two passes counts, so that a passing slowdown of the machine is not held against a setting."""
function secondpass(case,m,saved,alpha,dts,s)
    n=length(ROWS);run_setting(case,m,saved,alpha,dts,s;control=false)
    for r in ROWS[n+1:end]
        i=findfirst(x->x.control && x.case==case && x.dt==r.dt && x.setting==s && x.cap==r.cap,ROWS);q=ROWS[i]
        r.iters==q.iters && abs(r.rest/q.rest-1)<=1e-6 || error("CONTROL FAILED: repeat of $(label(s)) at dt $(r.dt) differs")
        @printf("CONTROL repeat %s dt %.4g %s: PASS, time ratio %.3f\n",case,r.dt,label(s),r.seconds/q.seconds)
        ROWS[i]=merge(q,(;seconds=min(q.seconds,r.seconds)))
    end
    flush(stdout)
end

function registered_run()
    kept=Dict{String,Any}()
    for (case,alpha) in (("dense",14.0),("lab",14.5))
        b,mc=HOST[case];m=P.to_backend(BE,mc)
        saved=open(deserialize,hl1(case,"state_checkpoint.jls"))
        saved["mesh_hashes"]==collect(b.hashes) || error("grid identity")
        saved["foil_sha256"]==sha(CONF[case]["foil"]) || error("foil identity")
        saved["source_sha256"]==P.freeair_source_signature() || error("solver source differs from HL1's")
        saved["alpha_deg"]==14.0 || error("saved incidence")
        dts=case=="dense" ? [saved["dt"],.02,.0625,.25] : [.0625,.25]
        println("\n",case,": ",m.nc," cells, saved dt ",saved["dt"],", dt_prev ",saved["dt_prev"],", Gamma ",saved["gamma"],", far field at ",alpha," deg")
        case=="lab" || saved["dt"]<.02 || error("saved step")
        allsettings(case,m,saved,alpha,dts)
        miss=[r.dt for r in ROWS if r.control && r.case==case && r.setting==first(SETTINGS) && !r.converged]
        isempty(miss) || run_setting(case,m,saved,alpha,miss,first(SETTINGS);maxit=1500,control=false)
        savetable()
        case=="lab" && realstep(case,m,saved,alpha,first(dts),first(SETTINGS))
        kept[case]=(;m,saved,alpha)
    end
    d=kept["dense"]
    report("dense","lab",(s,dt)->realstep("dense",d.m,d.saved,d.alpha,dt,s))
end
function smoke_run()
    b,mc=HOST["smoke"];m=P.to_backend(BE,mc);c=CONF["smoke"]
    cfg=config(c,first(SETTINGS),300);fs=P.FreeStream(;alpha=14.0)
    bc=P.freeair_bcset(m,fs;backend=BE);w=P.pbwork(m,bc,cfg);st=P.allocate_state(m;backend=BE)
    G,_,_=P.kutta_circulation(m,bc,cfg,fs;work=w)
    P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w)
    st.dt=.005
    for _ in 1:3
        ok,reason,_=P.pimple_step!(st,m,bc,w,cfg);ok || error("smoke step $reason")
        P.commit_level!(st)
    end
    saved=Dict{String,Any}("dt"=>st.dt,"dt_prev"=>st.dt_prev,"gamma"=>G)
    for f in P.STATE_FIELDS;saved[string(f)]=Array(getfield(st,f));end
    println("smoke: ",m.nc," cells")
    dts=[.005,.05]
    allsettings("smoke",m,saved,14.0,dts)
    run_setting("smoke",m,saved,14.0,[.05],first(SETTINGS);maxit=1500,control=false)
    savetable()
    realstep("smoke",m,saved,14.0,.05,(.99,60,1,1))
    report("smoke","smoke",(s,dt)->realstep("smoke",m,saved,14.0,dt,s))
    println("SMOKE OK, ",length(ROWS)," solves, ",length(STEPS)," real steps")
end
MODE=="run" ? registered_run() : smoke_run()
