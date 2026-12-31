# Where a steady march's largest momentum residuals sit while they grow. Arguments as bench.jl, plus at=<step>:<step>...
const AT=let a=[x for x in ARGS if startswith(x,"at=")];filter!(x->!startswith(x,"at="),ARGS);parse.(Int,split(a[1][4:end],':'));end
include("setup.jl")
function go()
    l=build_levels(1)[1];m,bc,cfg,st,w=l.m,l.bc,l.cfg,l.st,l.w;H(x)=Array(x)
    note("cells $(m.nc) blocks $(m.blk_ni) x $(m.blk_nj) NIW $(m.NIW) NIF $(m.NIF)")
    pv=P.PointVortex(;relax=.5,every=1,G=G0V);P.vortex_projection_start!(st,m,bc,cfg,FS,G0V;work=w)
    cb,ci,cj,xc,yc,vol,wd=H.((m.cblk,m.ci,m.cj,m.xc,m.yc,m.vol,m.wdist))
    function hook(s,r,led)
        show_step(s,r,led);r.step in AT || return
        P.steady_residual(s,m,bc,w,cfg);res=H(w.res)[1:m.nc];u=H(P.lev(s.ux,1));v=H(P.lev(s.uy,1));p=H(P.lev(s.p,1));mt=H(P.lev(s.mut,1))
        @printf("step %d ec %.2f its %d mom %.3e CL %.5f CD %.6f\n",r.step,r.ec,r.linear_its,r.steady,r.CL,r.CD)
        for c in partialsortperm(res,1:8;rev=true)
            @printf("   res %.2e blk %d i %3d j %3d  x %9.5f y %9.5f d %.1e area %.1e u %7.3f %7.3f p %7.3f mut/mu %.1e\n",res[c],cb[c],ci[c],cj[c],xc[c],yc[c],wd[c],vol[c],u[c],v[c],p[c],mt[c]/cfg.mu)
        end
        @printf("   above 1e-1 of the largest: %d cells; largest away from the strip block and the first 5 trailing-edge columns: %.2e\n",count(>(0.1*maximum(res)),res),
            maximum(res[c] for c in 1:m.nc if cb[c]==0 && !(m.NIW-5<ci[c]<=m.NIW+5 || m.NIW+m.NIF-5<ci[c]<=m.NIW+m.NIF+5)));flush(stdout)
    end
    r=P.freeair_steady!(st,m,bc,cfg,FS;opt=P.SteadyOptions(;OPTKW...),wall_cap=CAP,vortex=pv,max_steps=STEPS,steady_tol=1e-6,turb_steady_tol=1e-7,work=w,on_step=hook)
    note(@sprintf("%s %d steps CL %.6f CD %.7f",r.outcome,r.nstep,r.loads.CL,r.loads.CD))
end
Base.invokelatest(go)
