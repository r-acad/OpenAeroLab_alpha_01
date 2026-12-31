# What limits the number of steps? From one cached state (state=<name>) the steady march is run n=<steps> steps with each variant and the
# residual histories are compared. Variants: v=<name>:<name>..., defined below; pc=<prototype preconditioner> for all (default lu5_).
const EX=Dict{String,String}();for a in copy(ARGS);for k in ("state","v","n","pc");startswith(a,k*"=") && (EX[k]=split(a,'=')[2];filter!(!=(a),ARGS));end;end
include("setup.jl");include("block5.jl");include("labpc.jl")
const N=parse(Int,get(EX,"n","40"))
const VAR=Dict(      # (SteadyOptions fields, PBConfig fields)
        "old"=>((turb_growth=0.0,turb_updates=1,turb_relax=0.5),(;)),"oldE"=>((;turb_growth=0.0,turb_updates=1,turb_relax=0.5,ec=1e3,ec_max=1e3),(;)),
    "frozen"=>((ec=1e3,ec_max=1e3,dt_turb=1e-12),(;)))
"Any other name is g<growth>_n<updates>_r<relaxation>[_e<Ec>][_f<forcing>][_a<Anderson window>][_v<vortex interval>], e.g. g1_n2_r0.5_e1000."
function variant(v)
    haskey(VAR,v) && return VAR[v]
    key=Dict('g'=>:turb_growth,'n'=>:turb_updates,'r'=>:turb_relax,'e'=>:ec,'f'=>:forcing,'t'=>:dt_turb,'a'=>:anderson,'v'=>:vortex_every);o=Dict{Symbol,Any}()
    for q in split(v,'_');k=key[q[1]];o[k]=parse(fieldtype(P.SteadyOptions,k),q[2:end]);end
    haskey(o,:ec) && (o[:ec_max]=o[:ec]);((;o...),(;))
end
function limiter()
    l=build_levels(1)[1];d=open(deserialize,joinpath(OUT,"..","probe_"*EX["state"]*".jls"))
    for v in split(EX["v"],':')
        o,c=variant(v);foreach(f->copyto!(getfield(l.st,f),d[1][f]),P.STATE_FIELDS);l.st.t=0.0;l.st.nstep=0;P.set_farfield!(l.bc,l.m,FS,d[2];backend=BE)
        pv=P.PointVortex(;relax=.5,every=2,G=d[2]);cfg=P.with_config(l.cfg;c...)
        P.LAB_PC[]=get(o,:ec,5.0)<=5 ? nothing : (cw,w,m,bc,cf)->make_pc(get(EX,"pc","lu5_"),l,w,cw,bc,cf)
        r=try;P.freeair_steady!(l.st,l.m,l.bc,cfg,FS;opt=P.SteadyOptions(;ramp0=1.0,OPTKW...,o...),wall_cap=CAP,vortex=pv,max_steps=N,steady_tol=1e-10,turb_steady_tol=1e-7,work=l.w)
        finally;P.LAB_PC[]=nothing;end
        h=r.hist;q=[k for k in (1,2,5,10,20,30,40,60,80) if k<=length(h)]
        note(@sprintf("%-18s %s %d steps %d Krylov %.1f s CL %.6f CD %.6f rej %d",v,r.outcome,r.nstep,r.steady.krylov,r.wall,h[end].CL,h[end].CD,sum(values(r.tally);init=0)))
        println("          mom ",join((@sprintf("%d:%.1e",k,h[k].steady) for k in q)," "));println("          k   ",join((@sprintf("%d:%.1e",k,h[k].steady_k) for k in q)," "))
        println("          w   ",join((@sprintf("%d:%.1e",k,h[k].steady_w) for k in q)," "));flush(stdout)
    end
end
Base.invokelatest(limiter)
