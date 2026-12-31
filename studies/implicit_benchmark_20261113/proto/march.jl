# Prototype (private): pseudo-transient flow march with a first-order block LHS.
# Included into module CMeshSolverKA after flowlin.jl and krylov.jl.
# mode :dc      -> solve the assembled first-order block system (defect correction)
# mode :newton  -> solve the true (forward-FD) Jacobian system, preconditioned by the block solve
# The block solve is a lagged sparse LU for now (diagnostic stand-in for the line solver).

function lab_fd_jv_fwd!(out,v,s::KSol,backup,base,d0;rel=1e-7)
    r=Float64(s.rho_inf);u=max(hypot(Float64(s.uxi),Float64(s.uyi)),1e-3)
    E=r*(Float64(s.eint*s.T_inf)+0.5*u*u)
    scaled=max(maximum(abs,v[1])/r,maximum(abs,v[2])/(r*u),maximum(abs,v[3])/(r*u),maximum(abs,v[4])/E)
    scaled==0&&(foreach(o->fill!(o,0),out);return out)
    h=rel/scaled
    lab_trial!(s,backup,v,-h);_raw_residual_ka!(s,Int32(2),Int32(1))
    cur=_airfoil_residual(s)
    for k in 1:4;@. out[k]=(cur[k]-base[k])/h+d0*v[k];end
    for (d,b) in zip((s.rho,s.ux,s.uy,s.T),backup);copyto!(d,b);end
    out
end

mutable struct LabMarch
    kw;d0;backup;base;tv;to;delta;F;cfl::Float64;it::Int;since_factor::Int;history::Vector{Any}
end
function lab_march_init(s::KSol;cfl=10.)
    f4()=ntuple(_->similar(s.dtf),4)
    kw=build_airfoil_kinetic_block_workspace(s;block_length=64,block_scalar_type=Float64,fullvisc_block=true)
    LabMarch(kw,similar(s.dtf),map(copy,(s.rho,s.ux,s.uy,s.T)),f4(),f4(),f4(),f4(),nothing,cfl,0,typemax(Int)÷2,Any[])
end

"One flow step. Returns a NamedTuple; the state is advanced unless no physical step was found."
function lab_flow_step!(s::KSol,m::LabMarch;mode=:newton,lintol=0.05,maxit=40,refactor=5,fraction=0.2,after=nothing)
    NI,NJ=s.NI,s.NJ;state=(s.rho,s.ux,s.uy,s.T)
    _raw_residual_ka!(s,Int32(2),Int32(1))
    for (b,d) in zip(m.backup,state);copyto!(b,d);end     # includes the BC ghost cells just written
    for (b,r) in zip(m.base,_airfoil_residual(s));copyto!(b,r);end
    l2=lab_flow_l2(s)
    lab_d0!(m.d0,s,m.cfl);_airfoil_kinetic_build!(s,m.kw,m.d0)
    if m.F===nothing||m.since_factor>=refactor
        m.F=lu(lab_sparse(m.kw,NI,NJ,s.NIW,s.NIF));m.since_factor=0
    end
    m.since_factor+=1
    F=m.F;b=lab_pack(m.base)
    P!(z,v)=(z.=F\v;z)
    A!(y,x)=if mode===:newton
        lab_unpack!(m.tv,x,NI,NJ);lab_fd_jv_fwd!(m.to,m.tv,s,m.backup,m.base,m.d0);y.=lab_pack(m.to);y
    else
        lab_unpack!(m.tv,x,NI,NJ);lab_matvec!(m.to,m.tv,s,m.kw);y.=lab_pack(m.to);y
    end
    x,its,hist=lab_gmres(A!,P!,b;tol=lintol,restart=maxit,maxit=maxit)
    lab_unpack!(m.delta,x,NI,NJ)
    alpha=Float64(lab_physical_alpha(s,m.backup,m.delta,fraction));pa=alpha;ok=false
    for _ in 1:6
        lab_trial!(s,m.backup,m.delta,alpha)
        applyBC_ka!(s,Int32(2))
        ok=_airfoil_physical_state(state...)
        ok&&break
        alpha/=2
    end
    if !ok
        for (d,bk) in zip(state,m.backup);copyto!(d,bk);end
    end
    m.it+=1
    cl,cd=loads_ka(s)
    row=(;it=m.it,cfl=m.cfl,l2,its,lin=hist[end],alpha,pa,ok,cl=Float64(cl),cd=Float64(cd))
    push!(m.history,row)
    row
end
