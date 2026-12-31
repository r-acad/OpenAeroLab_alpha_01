# Where are the largest steady residuals of a cached state, and what is the turbulence model doing there? Then: n further steps of the steady
# march, and where k changes slowest. Arguments: tag case steady key=value ... state=<name> n=<steps>.
const EX=Dict{String,String}();for a in copy(ARGS);for k in ("state","n");startswith(a,k*"=") && (EX[k]=split(a,'=')[2];filter!(!=(a),ARGS));end;end
include("setup.jl")
function wherel()
    l=build_levels(1)[1];d=open(deserialize,joinpath(OUT,"..","probe_"*EX["state"]*".jls"));st,m,bc,w=l.st,l.m,l.bc,l.w;nc=m.nc
    foreach(f->copyto!(getfield(st,f),d[1][f]),P.STATE_FIELDS);P.set_farfield!(bc,m,FS,d[2];backend=BE);st.dt=2.5e-4;P.restore_level!(st)
    function report(title)
        cfg=l.cfg;P.restore_level!(st);P.steady_residual(st,m,bc,w,cfg);rm=copy(w.res);P.turb_update!(w,m,st,bc,cfg);T_=w.turb
        P.assemble_komega!(w,m,st,bc,cfg;time_term=false)
        P._relres_unsplit(T_.ksys,T_.k,T_.kshr,m,T_.res,T_.kin);rk=copy(T_.res);P._relres_unsplit(T_.wsys,T_.w,T_.wshr,m,T_.res,T_.win);rw=copy(T_.res)
        note(title)
        for (nm,r) in (("mom",rm),("k",rk),("w",rw))
            for c in partialsortperm(r,1:6;rev=true)
                S2=2*w.gux[c]^2+2*w.gvy[c]^2+(w.guy[c]+w.gvx[c])^2;D=.09*T_.k[c]*T_.w[c]
                @printf("  %-3s %.2e  i %3d j %2d  x %7.4f y %8.5f  d %.2e y+ %.1f  |u| %.3f  mut/mu %.2e  P/D %.2e  S/w %.2f  k/kin %.2e  F1 %.2f F2 %.2f cross %.1e split k %.1e w %.1e\n",nm,r[c],m.ci[c],m.cj[c],m.xc[c],m.yc[c],T_.wdist[c],
                    T_.wdist[c]*sqrt(sqrt(S2)/cfg.mu)/1.0,hypot(st.ux[c,1,1],st.uy[c,1,1]),st.mut[c,1,1]/cfg.mu,T_.Pk[c]/D,sqrt(S2)/T_.w[c],T_.k[c]/T_.kin,T_.F1[c],T_.F2[c],T_.cross[c],T_.kshr[c]/T_.ksys.diag[c],T_.wshr[c]/T_.wsys.diag[c])
            end
        end
        println("  cells with k residual above 1e-3: ",count(>(1e-3),rk),", omega: ",count(>(1e-3),rw),", momentum above 1e-2: ",count(>(1e-2),rm)," of ",nc);flush(stdout)
        rm,rk,rw
    end
    report("cached state")
    pv=P.PointVortex(;relax=.5,every=2,G=d[2]);k0=copy(st.rk[:,1,2])
    P.freeair_steady!(st,m,bc,l.cfg,FS;opt=P.SteadyOptions(;ramp0=1.0,OPTKW...),wall_cap=CAP,vortex=pv,max_steps=parse(Int,EX["n"]),steady_tol=1e-6,turb_steady_tol=1e-7,work=w)
    report("after $(EX["n"]) steps")
    dk=abs.(st.rk[:,1,2].-k0)./max.(k0,1e-30);c=partialsortperm(dk,1:4;rev=true);println("  largest relative change of k: ",join((@sprintf("i %d j %d x %.4f y %.5f %.1e",m.ci[q],m.cj[q],m.xc[q],m.yc[q],dk[q]) for q in c),"; "))
end
Base.invokelatest(wherel)
