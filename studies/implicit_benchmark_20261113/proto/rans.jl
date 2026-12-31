# Prototype (private): segregated implicit RANS march = Newton-Krylov flow step (two-level preconditioner on
# the first-order block matrix: line relaxation + agglomerated coarse solve) + implicit SST step (line solver).
# Included into CMeshSolverKA after flowlin, krylov, march, linesolve, sst_implicit, sst_lines, twogrid.
import Printf

mutable struct LabRANS
    kw;L;coarse;sst;scalar;d0;invdt;backup;base
    cfl::Float64;it::Int;rows::Vector{Any};since_build::Int;built_cfl::Float64
end
function lab_rans_init(s::KSol;cfl=20.,agg=(4,4))
    kw=build_airfoil_kinetic_block_workspace(s;block_length=min(64,s.NI),block_scalar_type=Float64,fullvisc_block=true)
    L=lab_lines_init(s,kw)
    LabRANS(kw,L,agg===nothing ? nothing : lab_coarse_init(s;fi=agg[1],fj=agg[2]),lab_sst_init(s),lab_scalar_init(s,L),
        similar(s.dtf),similar(s.dtf),map(copy,(s.rho,s.ux,s.uy,s.T)),ntuple(_->similar(s.dtf),4),cfl,0,Any[],div(typemax(Int),2),NaN)
end

"Flow Newton step at pseudo-CFL m.cfl with frozen eddy viscosity. The preconditioner is rebuilt when the CFL changed or every `lag` steps."
function lab_flow_newton!(s::KSol,m::LabRANS;lintol=0.05,maxit=40,fraction=0.2,lag=3,pre=1,post=1,blocks=:kinetic,delta=0.3)
    NI,NJ=s.NI,s.NJ;state=(s.rho,s.ux,s.uy,s.T);F4(v)=lab_fields(v,NI,NJ)
    t0=time()
    _raw_residual_ka!(s,Int32(2),Int32(1))
    for (b,d) in zip(m.backup,state);copyto!(b,d);end
    for (b,r) in zip(m.base,_airfoil_residual(s));copyto!(b,r);end
    l2=lab_flow_l2(s)
    lab_d0!(m.d0,s,m.cfl)
    if m.since_build>=lag||m.built_cfl!=m.cfl
        blocks===:roe ? lab_roe_build!(s,m.kw,m.d0;delta) : _airfoil_kinetic_build!(s,m.kw,m.d0)
        lab_lines_factor!(m.L,s,m.kw)
        m.coarse===nothing||lab_coarse_build!(m.coarse,s,m.kw)
        m.since_build=0;m.built_cfl=m.cfl
    end
    m.since_build+=1
    tbuild=time()-t0;t0=time()
    b=vcat(map(vec,m.base)...)
    A!(y,x)=(lab_fd_jv_fwd!(F4(y),F4(x),s,m.backup,m.base,m.d0);y)
    P!(z,v)=(m.coarse===nothing ? lab_line_precond!(F4(z),F4(v),s,m.kw,m.L;sweeps=pre+post) :
        lab_twogrid_precond!(F4(z),F4(v),s,m.kw,m.L,m.coarse;pre,post);z)
    x,its,hist=lab_gmres(A!,P!,b;tol=lintol,restart=maxit,maxit)
    delta=F4(x);tlin=time()-t0
    alpha=Float64(lab_physical_alpha(s,m.backup,delta,fraction));ok=false
    for _ in 1:6
        lab_trial!(s,m.backup,delta,alpha);applyBC_ka!(s,Int32(2))
        ok=_airfoil_physical_state(state...);ok&&break
        alpha/=2
    end
    ok||for (d,bk) in zip(state,m.backup);copyto!(d,bk);end
    (;l2,its,lin=hist[end],alpha,ok,tbuild,tlin)
end

"One coupled iteration: flow Newton step, then `sst_inner` implicit SST steps at pseudo-time dt_flow*turb_ratio."
function lab_rans_step!(s::KSol,m::LabRANS;turb_ratio=1.0,sst_inner=1,sst_relax=1.0,nut_relax=1.0,
        sst_solver=:lines,sst_tol=1e-3,kwargs...)
    r=lab_flow_newton!(s,m;kwargs...)
    @. m.invdt=m.d0/s.vol/turb_ratio
    t0=time();t=nothing
    for _ in 1:sst_inner
        t=sst_solver===:lines ? lab_sst_implicit_lines!(s,m.sst,m.scalar,m.invdt;relax=sst_relax,nut_relax,tol=sst_tol) :
            lab_sst_implicit!(s,m.sst,m.invdt;relax=sst_relax,nut_relax)
    end
    m.it+=1
    cl,cd=loads_ka(s)
    merge(r,(;it=m.it,cfl=m.cfl,dk=t.dkmax,dw=t.dwmax,tsst=time()-t0,cl=Float64(cl),cd=Float64(cd)))
end

"""March with a geometric CFL ramp. Loads every step; the six residuals every `every` steps.
Stops when CL and CD have stayed within `load_tol` (relative to max(|CL|,0.1), max(|CD|,0.001)) over the last
`window` steps and at least `min_steps` were taken. CSV rows per diagnostic if `csv` is given."""
function lab_rans_march!(s::KSol,m::LabRANS;nsteps=100,cflmax=1e3,growth=1.5,budget=Inf,every=5,csv=nothing,
        label="",ref=nothing,window=20,load_tol=1e-4,min_steps=window,quiet=false,rre=nothing,kwargs...)
    t0=time();io=csv===nothing ? nothing : open(csv,"w")
    io===nothing||println(io,"step,seconds,cfl,its,rho,mx,my,E,k,omega,dk,dw,mass,CL,CD")
    loads=Tuple{Float64,Float64}[];converged=false;nlocal=0
    xs=Vector{Float64}[];scale=rre===nothing ? nothing : lab_state_scale(s);since=0;nrre=0
    try
        for n in 1:nsteps
            r=lab_rans_step!(s,m;kwargs...);nlocal+=1
            if rre!==nothing&&r.cfl>=cflmax&&r.ok&&r.alpha>=0.99
                # Reduced-rank extrapolation once the CFL ramp is over: q+2 iterates every `cycle` steps.
                push!(xs,lab_state_vec(s));length(xs)>rre[1]+2&&popfirst!(xs);since+=1
                if since>=rre[2]&&length(xs)==rre[1]+2
                    lab_state_set!(s,lab_rre(xs,scale))&&(nrre+=1);empty!(xs);since=0
                    cl2,cd2=loads_ka(s);r=merge(r,(;cl=Float64(cl2),cd=Float64(cd2)))
                end
            elseif rre!==nothing
                empty!(xs);since=0
            end
            push!(loads,(r.cl,r.cd));length(loads)>window&&popfirst!(loads)
            if length(loads)==window&&nlocal>=min_steps
                cls=first.(loads);cds=last.(loads)
                converged=(maximum(cls)-minimum(cls))/max(abs(r.cl),0.1)<load_tol&&
                          (maximum(cds)-minimum(cds))/max(abs(r.cd),0.001)<load_tol
            end
            if n%every==0||n==1||converged||n==nsteps
                d=steady_airfoil_diagnostics_ka(s;corrected_wall_metric=true)
                six=[d.flow_l2...,d.turb_k_equation_l2,d.turb_omega_equation_l2]
                row=(;step=m.it,seconds=time()-t0,cfl=r.cfl,its=r.its,six,dk=r.dk,dw=r.dw,
                    mass=d.normalized_mass_imbalance,cl=r.cl,cd=r.cd)
                push!(m.rows,row)
                io===nothing||(println(io,join((row.step,row.seconds,row.cfl,row.its,six...,row.dk,row.dw,row.mass,row.cl,row.cd),','));flush(io))
                if !quiet
                    Printf.@printf("%s%4d t=%6.1f cfl=%6.0f its=%2d a=%.2f [build %.2f lin %.2f sst %.2f] six%s=%s mass=%.1e CL=%.6f CD=%.6f\n",
                        label,m.it,time()-t0,r.cfl,r.its,r.alpha,r.tbuild,r.tlin,r.tsst,ref===nothing ? "" : "/cold",
                        string(round.(ref===nothing ? six : six./ref;sigdigits=3)),row.mass,row.cl,row.cd)
                    flush(stdout)
                end
            end
            converged&&break
            m.cfl=r.ok&&r.alpha>=0.99 ? min(cflmax,m.cfl*growth) : max(1.,m.cfl*(r.ok ? max(0.5,r.alpha) : 0.25))
            time()-t0>budget&&break
        end
    finally
        io===nothing||close(io)
    end
    (;converged,steps=nlocal,seconds=time()-t0,extrapolations=nrre)
end
