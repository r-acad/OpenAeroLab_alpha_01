# Where the momentum residual of a finished run's saved state sits.   julia --project=pbcav/src/pbcav where_state.jl <new tag> <case> steady <bench arguments of the run> from=<state.jls>
const FROM=let a=only(x for x in ARGS if startswith(x,"from="));filter!(x->!startswith(x,"from="),ARGS);a[6:end];end
include("setup.jl")
function go()
    l=build_levels(1)[1];m,bc,cfg,st,w=l.m,l.bc,l.cfg,l.st,l.w;s=open(deserialize,FROM)
    for f in P.STATE_FIELDS;copyto!(getfield(st,f),reshape(s[string(f)],size(getfield(st,f))));end
    L0=P.airfoil_loads!(P.LoadsWork(m),st,m,bc,w,cfg,FS);P.set_farfield!(bc,m,FS,0.5*L0.CL)
    st.dt=2.5e-4;P.restore_level!(st);r=P.steady_residual(st,m,bc,w,cfg);k=P.turbulence_steady_residual(st,m,bc,w,cfg);println("CL ",L0.CL," mom ",r," k,w ",k)
    res=w.res[1:m.nc];u=P.lev(st.ux,1);v=P.lev(st.uy,1);p=P.lev(st.p,1);mt=P.lev(st.mut,1)
    for c in partialsortperm(res,1:24;rev=true)
        @printf("   res %.2e res*V %.2e blk %d i %3d j %3d  x %9.5f y %9.5f d %.1e area %.1e u %7.3f %7.3f p %7.3f mut/mu %.1e\n",res[c],res[c]*m.vol[c],m.cblk[c],m.ci[c],m.cj[c],m.xc[c],m.yc[c],m.wdist[c],m.vol[c],u[c],v[c],p[c],mt[c]/cfg.mu)
    end
    for q in (1e-1,1e-2,1e-3);println("cells above ",q," of the largest: ",count(>(q*maximum(res)),res));end
end
Base.invokelatest(go)
