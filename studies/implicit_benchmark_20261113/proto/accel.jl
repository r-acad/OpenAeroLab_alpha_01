# Prototype (private): reduced-rank extrapolation (RRE) of the outer coupled iteration. A slowly decaying
# mode with a nearly constant ratio is removed by extrapolating from the last q+2 iterates. The equations
# and each step are unchanged; an extrapolated state that is not physical is discarded.
# Included into CMeshSolverKA after rans.jl. Host code.

"State vector: conservative flow variables and log(k), log(omega), log(nu_t) of the interior cells."
function lab_state_vec(s::KSol)
    g=s.g;ir=g+1:g+s.NI;jr=g+1:g+s.NJ;e=Float64(s.eint)
    r=Array(view(s.rho,ir,jr));u=Array(view(s.ux,ir,jr));v=Array(view(s.uy,ir,jr));T=Array(view(s.T,ir,jr))
    vcat(vec(r),vec(r.*u),vec(r.*v),vec(@. r*(e*T+(u*u+v*v)/2)),
        vec(log.(max.(Array(view(s.tk,ir,jr)),1e-300))),vec(log.(max.(Array(view(s.tom,ir,jr)),1e-300))),
        vec(log.(max.(Array(view(s.nut,ir,jr)),1e-300))))
end
function lab_state_scale(s::KSol)
    n=s.NI*s.NJ;r=Float64(s.rho_inf);u=max(hypot(Float64(s.uxi),Float64(s.uyi)),1e-3);E=r*(Float64(s.eint*s.T_inf)+u*u/2)
    vcat(fill(1/r,n),fill(1/(r*u),n),fill(1/(r*u),n),fill(1/E,n),fill(1.0,3n))
end
"Write a state vector back; returns false (state untouched) if it is not physical."
function lab_state_set!(s::KSol,x)
    NI,NJ,g=s.NI,s.NJ,s.g;n=NI*NJ;e=Float64(s.eint);F(k)=reshape(view(x,(k-1)*n+1:k*n),NI,NJ)
    r=F(1);all(isfinite,x)&&minimum(r)>1e-4||return false
    u=F(2)./r;v=F(3)./r;E=F(4);T=@. (E/r-(u*u+v*v)/2)/e
    minimum(T)>1e-3||return false
    ir=g+1:g+NI;jr=g+1:g+NJ
    view(s.rho,ir,jr).=r;view(s.ux,ir,jr).=u;view(s.uy,ir,jr).=v;view(s.T,ir,jr).=T
    view(s.tk,ir,jr).=clamp.(exp.(F(5)),1e-12,1.0);view(s.tom,ir,jr).=max.(exp.(F(6)),1e-6)
    view(s.nut,ir,jr).=min.(exp.(F(7)),0.15)
    applyBC_ka!(s,Int32(2));_lab_sst_bc!(s)
    true
end

"RRE from iterates xs[1..q+2]: s = x1 + U*xi with xi minimising |u1 + W*xi| in the scaled norm."
function lab_rre(xs::Vector{Vector{Float64}},scale)
    q=length(xs)-2;q>=1||throw(ArgumentError("RRE needs at least three iterates"))
    U=[xs[j+1].-xs[j] for j in 1:q+1]
    W=hcat([(U[j+1].-U[j]).*scale for j in 1:q]...)
    xi=-(W\(U[1].*scale))
    out=copy(xs[1])
    for j in 1:q;out.+=xi[j].*U[j];end
    out
end
