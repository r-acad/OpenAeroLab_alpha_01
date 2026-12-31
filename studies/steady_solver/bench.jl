# One free-air run of an HL1 case with the solver in SOLVER (default: this folder's candidate), built as the app's worker builds it.
#   julia --startup-file=no --threads=N --project=<solver>/src/pbcav bench.jl <tag> <case: lab|dense|smoke> <march: time|steady> [key=value ...]
# key=value: a SteadyOptions field (ec=10, rre=2:8), a PB_* knob, or: cap=<s>, steps=<n>, alpha=<deg>, backend=cpu|cuda, levels=<n> (mesh
# sequencing), drop=<n> (run on the n-th coarsening of the mesh), ctol=<relative load change that ends a coarse level>, mesh=<PB_MESH>.  Output: results/<tag>/ (refused if it exists).
include("setup.jl")
const G0=take_g0()
function run_case()
    L=build_levels(1);note("mesh $(L[1].b.NI) x $(L[1].b.NJ), levels $(join(("$(l.m.nc)" for l in L)," "))")
    c=L[end];t0=time()
    G=isdefined(P,:lifting_circulation) ? P.lifting_circulation(c.m,c.bc,c.cfg,FS;work=c.w) : CH ? G0 : P.kutta_circulation(c.m,c.bc,c.cfg,FS;work=c.w)[1]
    P.vortex_projection_start!(c.st,c.m,c.bc,c.cfg,FS,G;work=c.w)
    note(@sprintf("lifting start G %.6f",G));info=Dict{String,Any}[]
    pv=P.PointVortex(;relax=K["PB_VORTEX_RELAX"],every=K["PB_VORTEX_EVERY"],G=G)
    if FROM!=""
        z=open(deserialize,FROM);for f in P.STATE_FIELDS;copyto!(getfield(c.st,f),reshape(z[string(f)],size(getfield(c.st,f))));end
        G=0.5*P.airfoil_loads!(P.LoadsWork(c.m;backend=BE),c.st,c.m,c.bc,c.w,c.cfg,FS).CL;pv.G=G;P.set_farfield!(c.bc,c.m,FS,G;backend=BE)
        c.st.dt=2.5e-4;P.restore_level!(c.st)
    end
    if MARCH=="steady" && LEVELS>1
        q=P.steady_coarse_start!(c.st,c.m,c.b,c.bc,c.cfg,FS,pv;baffle=PLAN,work=c.w,wall_cap=CAP,opt=P.SteadyOptions(;OPTKW...),tol=CTOL,on_step=show_step,steady_tol=K["PB_STEADY_TOL"],turb_steady_tol=K["PB_TURB_STEADY_TOL"])
        push!(info,Dict(string(k)=>v for (k,v) in pairs(q)));note("coarse start: $(info[end])")
    end
    f=L[1]
    r=open(joinpath(OUT,"loads_history.csv"),"w") do io
        MARCH=="steady" ? steady!(f,pv;opt=P.SteadyOptions(;OPTKW...),cap=CAP-(time()-t0),io) :
            (f.st.dt=min(f.cfg.dt,K["PB_START_DT"]);P.freeair_run!(f.st,f.m,f.bc,f.cfg,FS;wall_cap=CAP,vortex=pv,max_steps=STEPS,steady_tol=K["PB_STEADY_TOL"],
                turb_steady_tol=K["PB_TURB_STEADY_TOL"],history=io,work=f.w,on_step=show_step))
    end
    r,info,L,time()-t0
end
const R,INFO,LV,WALL=try;Base.invokelatest(run_case);finally;LOCK===nothing || AirfoilGPULock.release!(LOCK);end
const H=R.hist[end]
state=Dict(string(f)=>Array(getfield(LV[1].st,f)) for f in P.STATE_FIELDS)
d=Dict{String,Any}("tag"=>TAG,"case"=>CASE,"march"=>MARCH,"args"=>ARGS[4:end],"backend"=>BACK,"threads"=>Threads.nthreads(),"cells"=>LV[1].m.nc,"solver"=>SOLVER,
    "outcome"=>string(R.outcome),"refusal"=>R.refusal,"steps"=>R.nstep,"krylov"=>sum(r.linear_its for r in R.hist),"run_wall"=>R.wall,"wall_with_levels"=>WALL,
    "job_wall"=>time()-T0,"CL"=>R.loads.CL,"CD"=>R.loads.CD,"CM"=>R.loads.CM,"steady"=>H.steady,"steady_k"=>H.steady_k,"steady_w"=>H.steady_w,
    "Gamma_defect"=>H.Gamma_defect,"rejections"=>Dict(string(k)=>v for (k,v) in R.tally),"levels"=>INFO,
    "state_sha256"=>bytes2hex(sha256(reduce(vcat,[collect(reinterpret(UInt8,vec(state[string(f)]))) for f in P.STATE_FIELDS]))),
    "alpha"=>CONF["alpha"],"finished"=>string(now()))
MARCH=="steady" && (d["closing"]=R.steady.closing;d["accelerated"]=R.steady.accelerated;d["resets"]=R.steady.resets)
open(io->TOML.print(io,d;sorted=true),joinpath(OUT,"summary.toml"),"w")
open(io->serialize(io,state),joinpath(OUT,"state.jls"),"w")
note(@sprintf("%s: %s, %d steps, %d Krylov, march %.1f s, with levels %.1f s, CL %.8f CD %.8f, state %s",TAG,R.outcome,R.nstep,d["krylov"],R.wall,WALL,R.loads.CL,R.loads.CD,d["state_sha256"][1:12]))
