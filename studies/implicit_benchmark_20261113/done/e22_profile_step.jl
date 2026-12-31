# E22: where does a fine-level step spend its time? (converged E21 state, CFL 1000, Roe blocks)
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","twogrid.jl","roeblocks.jl","accel.jl","rans.jl","sequencing.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
using LinearAlgebra
let e=LABSTATE[:e21],s=e.s
    NI,NJ=s.NI,s.NJ;F4(v)=M.lab_fields(v,NI,NJ);n=4NI*NJ
    println("BLAS threads ",BLAS.get_num_threads()," julia threads ",Threads.nthreads())
    m=M.lab_rans_init(s;cfl=1e3,agg=(4,4))
    state=(s.rho,s.ux,s.uy,s.T)
    M._raw_residual_ka!(s,Int32(2),Int32(1))
    for (b,d) in zip(m.backup,state);copyto!(b,d);end
    for (b,r) in zip(m.base,M._airfoil_residual(s));copyto!(b,r);end
    M.lab_d0!(m.d0,s,1e3)
    tm(f;n=10)=(f();minimum(@elapsed(f()) for _ in 1:n))
    @printf("residual %.4f | d0 %.4f | roe build %.4f | kinetic build %.4f | line factor %.4f | coarse build %.4f\n",
        tm(()->M._raw_residual_ka!(s,Int32(2),Int32(1))),tm(()->M.lab_d0!(m.d0,s,1e3)),tm(()->M.lab_roe_build!(s,m.kw,m.d0;delta=0.3)),
        tm(()->M._airfoil_kinetic_build!(s,m.kw,m.d0);n=3),tm(()->M.lab_lines_factor!(m.L,s,m.kw)),tm(()->M.lab_coarse_build!(m.coarse,s,m.kw);n=3))
    M.lab_roe_build!(s,m.kw,m.d0;delta=0.3);M.lab_lines_factor!(m.L,s,m.kw);M.lab_coarse_build!(m.coarse,s,m.kw)
    b=vcat(map(vec,m.base)...);x=randn(n).*1e-6;y=similar(b);z=similar(b)
    @printf("FD Jv %.4f | 2grid V(1,1) %.4f | V(0,1) %.4f | V(1,0) %.4f | one line sweep %.4f | block residual %.4f | coarse correct %.4f\n",
        tm(()->M.lab_fd_jv_fwd!(F4(y),F4(x),s,m.backup,m.base,m.d0)),
        tm(()->M.lab_twogrid_precond!(F4(z),F4(b),s,m.kw,m.L,m.coarse)),
        tm(()->M.lab_twogrid_precond!(F4(z),F4(b),s,m.kw,m.L,m.coarse;pre=0,post=1)),
        tm(()->M.lab_twogrid_precond!(F4(z),F4(b),s,m.kw,m.L,m.coarse;pre=1,post=0)),
        tm(()->M.lab_line_smooth!(F4(z),F4(b),s,m.kw,m.L)),
        tm(()->M.lab_block_residual!(m.L,F4(b),F4(z),s,m.kw)),
        tm(()->M.lab_coarse_correct!(F4(z),m.L.r,m.coarse)))
    @printf("dot %.5f | axpy %.5f | vcat base %.4f | trial+BC %.4f | sst step %.4f | diagnostics %.4f | loads %.5f | state_vec %.4f\n",
        tm(()->dot(b,x)),tm(()->axpy!(0.5,b,y)),tm(()->vcat(map(vec,m.base)...)),
        tm(()->(M.lab_trial!(s,m.backup,F4(x),0.0);M.applyBC_ka!(s,Int32(2)))),
        tm(()->(@. m.invdt=m.d0/s.vol;M.lab_sst_implicit_lines!(s,m.sst,m.scalar,m.invdt));n=3),
        tm(()->M.steady_airfoil_diagnostics_ka(s;corrected_wall_metric=true);n=3),tm(()->M.loads_ka(s)),tm(()->M.lab_state_vec(s);n=3))
    A!(yy,xx)=(M.lab_fd_jv_fwd!(F4(yy),F4(xx),s,m.backup,m.base,m.d0);yy)
    P!(zz,v)=(M.lab_twogrid_precond!(F4(zz),F4(v),s,m.kw,m.L,m.coarse);zz)
    t=@elapsed (r=M.lab_gmres(A!,P!,b;tol=1e-12,restart=20,maxit=20))
    @printf("GMRES 20 iterations: %.3fs total = %.4f per iteration\n",t,t/20)
end
