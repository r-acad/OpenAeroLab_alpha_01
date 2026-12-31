# Prototype (private): flat-vector right-preconditioned GMRES and a finite-difference Jv for diagnostics.
# Included into module CMeshSolverKA after flowlin.jl.

const _LAB_KRYLOV_POOL=Dict{Int,Vector{Vector{Float64}}}()
struct _LabStride;pool::Vector{Vector{Float64}};n::Int;phase::Int;end
function Base.getindex(p::_LabStride,k::Int)
    slot=1+2*(k-1)+p.phase+1                 # slot 1 is the work vector
    while length(p.pool)<slot;push!(p.pool,Vector{Float64}(undef,p.n));end
    p.pool[slot]
end
# Krylov vectors are reused between calls and created only when an iteration first needs them
# (a fresh basis of 60 vectors of a 173k-cell mesh is several hundred MB of page faults per solve).
struct _LabPoolView;pool::Vector{Vector{Float64}};offset::Int;n::Int;end
function Base.getindex(p::_LabPoolView,k::Int)
    while length(p.pool)<p.offset+k;push!(p.pool,Vector{Float64}(undef,p.n));end
    p.pool[p.offset+k]
end
"Right-preconditioned restarted GMRES on flat vectors. A!(y,x) and P!(z,v) are callables. Returns (x, iterations, true relative residual history)."
function lab_gmres(A!,P!,b::Vector{Float64};tol=1e-2,restart=60,maxit=120)
    n=length(b);x=zeros(n);r=copy(b);beta0=norm(b);hist=Float64[1.0];total=0
    beta0==0&&return x,0,hist
    pool=get!(()->Vector{Float64}[],_LAB_KRYLOV_POOL,n)
    # interleaved slots so that short solves touch few vectors: w, then V[1], Z[1], V[2], Z[2], ...
    w=_LabPoolView(pool,0,n)[1]
    V=_LabStride(pool,n,0);Z=_LabStride(pool,n,1)
    while total<maxit
        beta=norm(r);beta<=tol*beta0&&break
        V[1].=r./beta;H=zeros(restart+1,restart);g=zeros(restart+1);g[1]=beta
        cs=zeros(restart);sn=zeros(restart);k=0
        for j in 1:restart
            P!(Z[j],V[j]);A!(w,Z[j]);total+=1
            for i in 1:j;H[i,j]=dot(w,V[i]);w.-=H[i,j].*V[i];end
            H[j+1,j]=norm(w);V[j+1].=w./H[j+1,j]
            for i in 1:j-1
                t=cs[i]*H[i,j]+sn[i]*H[i+1,j];H[i+1,j]=-sn[i]*H[i,j]+cs[i]*H[i+1,j];H[i,j]=t
            end
            d=hypot(H[j,j],H[j+1,j]);cs[j]=H[j,j]/d;sn[j]=H[j+1,j]/d;H[j,j]=d;H[j+1,j]=0
            g[j+1]=-sn[j]*g[j];g[j]=cs[j]*g[j];k=j
            push!(hist,abs(g[j+1])/beta0)
            (abs(g[j+1])<=tol*beta0||total>=maxit)&&break
        end
        yk=UpperTriangular(H[1:k,1:k])\g[1:k]
        for i in 1:k;x.+=yk[i].*Z[i];end
        A!(w,x);r.=b.-w
        push!(hist,norm(r)/beta0)   # true residual at the restart
    end
    x,total,hist
end

"Central finite-difference action of (d0 + dR/dU) on a conservative direction (tuple fields), current limiter."
function lab_fd_jv!(out,v,s::KSol,backup,d0;rel=1e-6)
    r=Float64(s.rho_inf);u=max(hypot(Float64(s.uxi),Float64(s.uyi)),1e-3)
    E=r*(Float64(s.eint*s.T_inf)+0.5*u*u)
    scaled=max(maximum(abs,v[1])/r,maximum(abs,v[2])/(r*u),maximum(abs,v[3])/(r*u),maximum(abs,v[4])/E)
    scaled==0&&(foreach(o->fill!(o,0),out);return out)
    h=rel/scaled
    lab_trial!(s,backup,v,-h);_raw_residual_ka!(s,Int32(2),Int32(1))
    plus=map(copy,_airfoil_residual(s))
    lab_trial!(s,backup,v,h);_raw_residual_ka!(s,Int32(2),Int32(1))
    minus=_airfoil_residual(s)
    for k in 1:4;@. out[k]=(plus[k]-minus[k])/(2h)+d0*v[k];end
    for (d,b) in zip((s.rho,s.ux,s.uy,s.T),backup);copyto!(d,b);end
    out
end
