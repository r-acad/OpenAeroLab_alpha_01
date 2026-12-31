# The k-omega update on a frozen flow: from a cached state, n updates with the flow held, with several settings. How fast can it converge alone?
const EX=Dict{String,String}();for a in copy(ARGS);for k in ("state","n");startswith(a,k*"=") && (EX[k]=split(a,'=')[2];filter!(!=(a),ARGS));end;end
include("setup.jl")
function alone()
    l=build_levels(1)[1];d=open(deserialize,joinpath(OUT,"..","probe_"*EX["state"]*".jls"));N=parse(Int,EX["n"]);st,m,bc,w=l.st,l.m,l.bc,l.w
    for (name,dt,relax,c) in (("lagged",1e6,1.0,(;)),("g 0.3",1e6,1.0,(turb_growth=0.3,)),("g 1",1e6,1.0,(turb_growth=1.0,)),("g 1 relax .5",1e6,0.5,(turb_growth=1.0,)),
            ("g 3",1e6,1.0,(turb_growth=3.0,)),("g 1 dt 2.5",2.5,1.0,(turb_growth=1.0,)))
        foreach(f->copyto!(getfield(st,f),d[1][f]),P.STATE_FIELDS);P.set_farfield!(bc,m,FS,d[2];backend=BE);P.restore_level!(st)
        cfg=P.with_config(l.cfg;turb_mut=:frozen,c...);st.dt=dt;h=Tuple{Float64,Float64}[];t=time();sw=0
        P.turb_update!(w,m,st,bc,cfg)
        for k in 1:N
            r=P.komega_solve!(w,m,st,bc,cfg;relax);P.turb_update!(w,m,st,bc,cfg);sw+=sum(w.turb.sweeps)
            for f in (st.rk,st.rw,st.mut);copyto!(P.lev(f,2),P.lev(f,1));end
            push!(h,P.komega_residual(w,m,st,bc,cfg;time_term=false,unsplit=true))
            r.finite || (note("not finite");break)
        end
        q=[k for k in (1,2,5,10,20,40,80,160) if k<=length(h)]
        note(@sprintf("%-26s %d updates %.2f s sweeps %d converged %s",name,length(h),time()-t,sw,"-"));println("     k ",join((@sprintf("%d:%.1e",k,h[k][1]) for k in q)," "));println("     w ",join((@sprintf("%d:%.1e",k,h[k][2]) for k in q)," "));flush(stdout)
    end
end
Base.invokelatest(alone)
