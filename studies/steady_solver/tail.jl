# Why does the residual's tail stall? From a stored state (state=<path of state.jls>, G=<circulation>), n steps with each variant of set=<a|b>.
const EX=Dict{String,String}();for a in copy(ARGS);for k in ("state","n","set");startswith(a,k*"=") && (EX[k]=split(a,'=';limit=2)[2];filter!(!=(a),ARGS));end;end
include("setup.jl")
function tail()
    l=build_levels(1)[1];d=open(deserialize,EX["state"]);N=parse(Int,EX["n"]);st,m,bc,w=l.st,l.m,l.bc,l.w
    lw=P.LoadsWork(m;backend=BE);EVERY[]=typemax(Int)
    V=Dict("a"=>[("base",(;)),("no anderson",(anderson=0,)),("window 10",(anderson=10,))],"b"=>[("forcing 0.03",(forcing=0.03,)),("ec 50",(ec=50.0,ec_max=50.0)),("theta_ref 1e-2",(theta_ref=1e-2,))],
        "c"=>[("accept 3",(accept=3.0,)),("dt_turb 25",(dt_turb=25.0,)),("theta floor",(theta_tol=1e-8,))],
        "f"=>[("base",(;)),("no anderson",(anderson=0,))],"g"=>[("cpl_abs 0.03",(cpl_abs=0.03,)),("window 8",(anderson=8,))],
        "h"=>[("theta_ref 4e-2",(theta_ref=4e-2,)),("theta_ref 1",(theta_ref=1.0,))],
        "d"=>[("base",(;)),("ec 20",(ec=20.0,ec_max=20.0))],"e"=>[("window 60",(anderson=60,)),("dt_turb 25",(dt_turb=25.0,)),("ev 1e5",(ev=1e5,))])[EX["set"]]
    for (name,o) in V
        for f in P.STATE_FIELDS;copyto!(getfield(st,f),d[string(f)]);end;P.restore_level!(st)
        L=P.airfoil_loads!(lw,st,m,bc,w,l.cfg,FS);pv=P.PointVortex(;relax=0.5,every=1,G=0.5*L.CL);P.set_farfield!(bc,m,FS,pv.G;backend=BE)
        st.dt=2.5e-4;if name==V[1][1]          # where the momentum residual sits
            s=P.steady_residual(st,m,bc,w,l.cfg);note(@sprintf("start steady %.3e, CL %.8f",s,L.CL))
            q=abs.(Array(w.res))[1:m.nc];ix=partialsortperm(q,1:6;rev=true)
            for c in ix;note(@sprintf("     residual %.2e at i %d j %d x %.4f y %.5f",q[c],m.ci[c],m.cj[c],m.xc[c],m.yc[c]));end
        end
        t=time();r=P.freeair_steady!(st,m,bc,l.cfg,FS;opt=P.SteadyOptions(;ramp0=1.0,o...),wall_cap=CAP,vortex=pv,max_steps=N,steady_tol=1e-6,turb_steady_tol=1e-7,work=w)
        h=r.hist;note(@sprintf("%-16s %s %d steps %d krylov %.1f s: ",name,r.outcome,length(h),r.steady.krylov,time()-t)*join((@sprintf("%.1e",h[k].steady) for k in 1:max(1,length(h)÷12):length(h))," "));flush(stdout)
    end
end
Base.invokelatest(tail)
