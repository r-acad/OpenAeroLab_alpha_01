# What every step of a steady run asks of the coupled linear solve: the solver's own measure and an error measure of velocity and pressure, by field.
#   demand.jl <repo> <private root> <input.toml> <foil> <mesh level> <alpha> <out.csv> [wall cap, s]
src_=replace(read(joinpath(@__DIR__,"stop_runs.jl"),String),"\r\n"=>"\n");include_string(Main,src_[1:first(findfirst("function main()",src_))-1],joinpath(@__DIR__,"stop_runs.jl"))
const ROWS=Vector{Any}[]
@eval P @kernel function _k_lab_scale!(y,x,a,d,nc::Int32);i=@index(Global);@inbounds begin;k=(i-1)÷nc;c=i-k*nc;y[i]=x[i]/(k<2 ? a[c] : d[c]);end;end
@eval P function cpl_fgmres!(cw::CoupledWork,w,m::PBMesh,bc,cfg)
    be=cfg.backend;nc=m.nc;f(x)=(_launch!(_k_lab_scale!,be,cw.N,cw.Y,x,w.a,w.psys.diag,Int32(nc));pb_sync(be);[sqrt(sum(abs2,cfield(cw.Y,k,nc))/nc) for k in 1:3])
    own=let;_launch!(_k_cpl_mul!,be,cw.N,cw.T1,cw.Wt,cw.R);pb_sync(be);[sqrt(sum(abs2,cfield(cw.T1,k,nc))) for k in 1:3];end
    n0=f(cw.R);t=time();r=_cpl_fgmres!(cw,w,m,bc,cfg,cpl_apply!,cpl_precond!,cpl_dot);t=time()-t;cpl_apply!(cw.Y,cw.dx,cw,w,m,bc,cfg);copyto!(cw.T1,cw.R);_launch!(_k_cpl_sub!,be,cw.N,cw.T1,cw.Y);pb_sync(be);n1=f(cw.T1)
    push!($(Main).ROWS,Any[length($(Main).ROWS)+1,r.iters,t,r.r0,r.rest,own...,n0...,n1...,cfg.mom_tol,cfg.theta_tol,cfg.pseudo_ec]);r
end
function main()
    c=setup();pv=c.vortex(c.G);q=P.steady_coarse_start!(c.st,c.m,c.b,c.bc,c.cfg,c.fs,pv;baffle=c.plan,work=c.w,wall_cap=600.0,c.tol...);say(P.coarse_start_line(q));empty!(ROWS)
    r=P.freeair_steady!(c.st,c.m,c.bc,c.cfg,c.fs;wall_cap=CAP,vortex=pv,work=c.w,c.tol...);say("$(r.outcome) $(r.nstep) steps $(r.steady.krylov) iterations $(round(r.wall;digits=1)) s, CL $(r.loads.CL) CD $(r.loads.CD)")
    open(ARGS[7],"w") do io;println(io,"solve,its,s,r0,rest,own_u,own_v,own_p,err0_u,err0_v,err0_p,err1_u,err1_v,err1_p,mom_tol,theta_tol,ec");for x in ROWS;println(io,join(x,','));end;end
    for x in ROWS[unique(round.(Int,range(1,length(ROWS),26)))];@printf("solve %3d its %3d r0 %.1e -> %.1e (u %.0e v %.0e p %.0e)  error u %.0e -> %.0e, p %.0e -> %.0e  mom_tol %.0e theta_tol %.0e ec %.0f\n",x[1],x[2],x[4:8]...,x[9],x[12],x[11],x[14],x[15:17]...);end
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"demands on the linear solver");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("demands"));Base.invokelatest(main);finally;AirfoilGPULock.release!(H);end
