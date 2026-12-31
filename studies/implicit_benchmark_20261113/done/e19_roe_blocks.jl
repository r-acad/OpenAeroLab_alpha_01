# E19: Roe first-order preconditioner matrix against the kinetic one. GMRES iterations on the true Jacobian
# with the exact LU of each matrix and with the two-grid cycle, short-side (0) and long-side (1) time steps.
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","twogrid.jl","rans.jl","sequencing.jl","roeblocks.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
using SparseArrays,LinearAlgebra
function e19(sc,cases)
    NI,NJ,NIW,NIF=sc.NI,sc.NJ,sc.NIW,sc.NIF
    names=(:rho,:ux,:uy,:T,:tk,:tom,:nut);start=LABSTATE[:e15_start]
    for (n,v) in zip(names,start);copyto!(getproperty(sc,n),v);end
    M.applyBC_ka!(sc,Int32(2));M._lab_sst_bc!(sc)
    state=(sc.rho,sc.ux,sc.uy,sc.T);backup=map(copy,state)
    M._raw_residual_ka!(sc,Int32(2),Int32(1))
    for (b,d) in zip(backup,state);copyto!(b,d);end
    base=map(copy,M._airfoil_residual(sc));b=vcat(vec.(base)...);d0=similar(sc.dtf)
    kw=M.build_airfoil_kinetic_block_workspace(sc;block_length=64,block_scalar_type=Float64,fullvisc_block=true)
    L=M.lab_lines_init(sc,kw);F4(v)=M.lab_fields(v,NI,NJ);C=M.lab_coarse_init(sc;fi=4,fj=4)
    perm(v)=vec(permutedims(reshape(v,NI,NJ,4),(3,1,2)));iperm(v)=vec(permutedims(reshape(v,4,NI,NJ),(2,3,1)))
    for (mode,cfl) in cases
        M.LAB_D0_MODE[]=mode;M.lab_d0!(d0,sc,cfl)
        Atrue!(y,x)=(M.lab_fd_jv_fwd!(F4(y),F4(x),sc,backup,base,d0);y)
        @printf("mode %d CFL %.0e\n",mode,cfl)
        for (label,build!) in (("kinetic",()->M._airfoil_kinetic_build!(sc,kw,d0)),
                               ("Roe d=0.1",()->M.lab_roe_build!(sc,kw,d0;delta=0.1)),
                               ("Roe d=0.02",()->M.lab_roe_build!(sc,kw,d0;delta=0.02)),
                               ("Roe d=0.3",()->M.lab_roe_build!(sc,kw,d0;delta=0.3)))
            tb=@elapsed build!()
            M.lab_lines_factor!(L,sc,kw);M.lab_coarse_build!(C,sc,kw)
            F=lu(M.lab_sparse(kw,NI,NJ,NIW,NIF))
            Plu!(zz,v)=(zz.=iperm(F\perm(v));zz)
            P2!(zz,v)=(M.lab_twogrid_precond!(F4(zz),F4(v),sc,kw,L,C);zz)
            x,its,hist=M.lab_gmres(Atrue!,Plu!,b;tol=5e-2,restart=80,maxit=80)
            t=time();x2,its2,hist2=M.lab_gmres(Atrue!,P2!,b;tol=5e-2,restart=80,maxit=80);t2=time()-t
            @printf("  %-11s build %.3fs | exact LU: its %3d (%.2e) | 2grid V(1,1): its %3d (%.2e) %.2fs\n",label,tb,its,hist[end],its2,hist2[end],t2);flush(stdout)
        end
    end
    M.LAB_D0_MODE[]=0
    for (d,bk) in zip(state,backup);copyto!(d,bk);end
end
e19(LABSTATE[:e14].s,((0,1e3),(0,1e4),(1,100.),(1,1000.)))
