# Linear-solver probe: a steady march of `steps` pseudo-steps gives a state; then the frozen (u, v, p) system of one step at each convective
# ratio is solved with several right preconditioners, to the same relative residual. Arguments as bench.jl (tag case steady key=value ...),
# plus ecs=5:20:100 (ratios) and eta=<relative goal>. Prints one line per ratio and preconditioner.
using SparseArrays,LinearAlgebra
const EXTRA=Dict{String,String}();for a in copy(ARGS);for k in ("ecs","eta","pcs","state");startswith(a,k*"=") && (EXTRA[k]=split(a,'=')[2];filter!(!=(a),ARGS));end;end
include("setup.jl")
const ECS=parse.(Float64,split(get(EXTRA,"ecs","5:20:100:1000"),':'));const ETA=parse(Float64,get(EXTRA,"eta","0.01"))
const STATE=get(EXTRA,"state","default")
const PCS=split(get(EXTRA,"pcs","simplec:lu5:lu5w"),':')
include("block5.jl")

function probe()
    l=build_levels(1)[1];G,_,_=P.kutta_circulation(l.m,l.bc,l.cfg,FS;work=l.w);P.vortex_projection_start!(l.st,l.m,l.bc,l.cfg,FS,G;work=l.w)
    # the developed state is kept in OUTROOT/probe_<state>.jls, so that further probes start at once
    fs=joinpath(OUT,"..","probe_"*STATE*".jls")
    if isfile(fs)
        d=open(deserialize,fs);foreach(f->copyto!(getfield(l.st,f),d[1][f]),P.STATE_FIELDS);P.set_farfield!(l.bc,l.m,FS,d[2];backend=BE);res=d[3]
    else
        pv=P.PointVortex(;relax=.5,every=2,G=G);r=steady!(l,pv;opt=P.SteadyOptions(;OPTKW...),cap=CAP);res=r.hist[end].steady
        note(@sprintf("state after %d steps (%s): CL %.6f CD %.6f steady %.3e",r.nstep,r.outcome,r.loads.CL,r.loads.CD,res))
        open(io->serialize(io,(Dict(f=>Array(getfield(l.st,f)) for f in P.STATE_FIELDS),pv.G,res)),fs,"w")
    end
    st,m,bc,w=l.st,l.m,l.bc,l.w;st0=deepcopy(st);nc=m.nc
    for ec in ECS
        o=P.SteadyOptions(;OPTKW...)
        cfg=P.with_config(l.cfg;pseudo_ec=ec,pseudo_ev=o.ev,pseudo_dtmax=o.dtmax,mom_tol=0.3*res,theta_tol=o.theta_tol,cpl_eta=ETA,cpl_abs=0.0,cpl_maxit=300,turb_mut=:frozen,extrapolate=false)
        for f in P.STATE_FIELDS;copyto!(getfield(st,f),getfield(st0,f));end;st.dt=o.dt_continuity;P.restore_level!(st)
        P.turb_update!(w,m,st,bc,cfg;level=2);P.assemble_momentum!(w,m,st,bc,cfg,st.t+st.dt)
        w.cpl===nothing && (w.cpl=P.CoupledWork(m,w,cfg));cw=w.cpl;P.cpl_freeze!(cw,w,m,st,bc,cfg,st.t+st.dt,true)
        for pc in PCS
            t=time()
            f=if pc=="simplec";P.cpl_precond!
            elseif pc in ("lu5","lu5w","lu5n");F=lu(block5(w,cw,m,bc,cfg;wide=pc=="lu5w",newton=pc!="lu5n"));(z,r,a...)->(copyto!(z,F\rowop!(collect(r),w,m,bc)))
            else make_pc(pc,l,w,cw,bc,cfg) end
            ts=time()-t;t=time();R=P._cpl_fgmres!(cw,w,m,bc,cfg,P.cpl_apply!,f,P.cpl_dot)
            note(@sprintf("Ec %6g  %-10s its %3d conv %5s rel %.2e  setup %.2f s solve %.2f s",ec,pc,R.iters,R.converged,R.rest/R.r0,ts,time()-t))
        end
    end
end
Base.invokelatest(probe)
