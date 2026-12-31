# Continue a saved state with other steady-mode options.   arguments as bench.jl, plus from=<state.jls>; the run is not saved
const FROM=let a=only(x for x in ARGS if startswith(x,"from="));filter!(x->!startswith(x,"from="),ARGS);a[6:end];end
include("setup.jl")
function go()
    l=build_levels(1)[1];m,bc,cfg,st,w=l.m,l.bc,l.cfg,l.st,l.w;s=open(deserialize,FROM)
    for f in P.STATE_FIELDS;copyto!(getfield(st,f),reshape(s[string(f)],size(getfield(st,f))));end
    G=0.5*P.airfoil_loads!(P.LoadsWork(m;backend=BE),st,m,bc,w,cfg,FS).CL;P.set_farfield!(bc,m,FS,G;backend=BE)
    pv=P.PointVortex(;relax=.5,every=1,G);st.dt=2.5e-4;P.restore_level!(st);n0=st.nstep
    r=P.freeair_steady!(st,m,bc,cfg,FS;opt=P.SteadyOptions(;OPTKW...),wall_cap=CAP,vortex=pv,max_steps=STEPS,steady_tol=1e-6,turb_steady_tol=1e-7,work=w)
    for (i,h) in enumerate(r.hist);(i<=6 || i%10==0) && @printf("%4d its %3d ec %5.1f mom %.2e k %.2e w %.2e CL %.8f CD %.8f\n",i,h.linear_its,h.ec,h.steady,h.steady_k,h.steady_w,h.CL,h.CD);end
    println(TAG," ",r.outcome," ",r.nstep," steps ",r.steady)
end
Base.invokelatest(go)
