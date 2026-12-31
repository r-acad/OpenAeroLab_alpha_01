# The steady march with a prototype preconditioner of block5.jl (pc=<name>, e.g. lu5_ or v_ji) in place of the installed one: what the
# march needs when the linear solver no longer limits the pseudo-step. Arguments otherwise as bench.jl.
const PCN=(i=findfirst(startswith("pc="),ARGS);v=split(ARGS[i],'=')[2];deleteat!(ARGS,i);v)
include("setup.jl");include("block5.jl")
include("labpc.jl")
function run_lu()
    l=build_levels(1)[1];G,_,_=P.kutta_circulation(l.m,l.bc,l.cfg,FS;work=l.w);P.vortex_projection_start!(l.st,l.m,l.bc,l.cfg,FS,G;work=l.w)
    pv=P.PointVortex(;relax=.5,every=2,G=G);P.LAB_PC[]=(cw,w,m,bc,cfg)->make_pc(PCN,l,w,cw,bc,cfg)
    r=try;steady!(l,pv;opt=P.SteadyOptions(;OPTKW...),cap=CAP);finally;P.LAB_PC[]=nothing;end
    note(@sprintf("%s: %s, %d steps, %d Krylov, %.1f s, CL %.8f CD %.8f steady %.2e k %.2e w %.2e rejections %s",TAG,r.outcome,r.nstep,r.steady.krylov,r.wall,r.loads.CL,r.loads.CD,
        r.hist[end].steady,r.hist[end].steady_k,r.hist[end].steady_w,r.tally))
end
Base.invokelatest(run_lu)
