# E13: two-level preconditioner (line smoother + agglomerated coarse LU) against lines-only and exact LU,
# on the true Jacobian system at the near-converged cold-start state, CFL 300 ... 1e5.
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","rans.jl","sequencing.jl","twogrid.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
using SparseArrays,LinearAlgebra
function e13(sc,cfls)
    NI,NJ,NIW,NIF=sc.NI,sc.NJ,sc.NIW,sc.NIF
    state=(sc.rho,sc.ux,sc.uy,sc.T);backup=map(copy,state)
    M._raw_residual_ka!(sc,Int32(2),Int32(1))
    for (b,d) in zip(backup,state);copyto!(b,d);end
    base=map(copy,M._airfoil_residual(sc));b=vcat(vec.(base)...);d0=similar(sc.dtf)
    kw=M.build_airfoil_kinetic_block_workspace(sc;block_length=64,block_scalar_type=Float64,fullvisc_block=true)
    L=M.lab_lines_init(sc,kw);F4(v)=M.lab_fields(v,NI,NJ)
    perm(v)=vec(permutedims(reshape(v,NI,NJ,4),(3,1,2)));iperm(v)=vec(permutedims(reshape(v,4,NI,NJ),(2,3,1)))
    C44=M.lab_coarse_init(sc;fi=4,fj=4);C84=M.lab_coarse_init(sc;fi=12,fj=8);C42=M.lab_coarse_init(sc;fi=4,fj=2)
    for cfl in cfls
        M.lab_d0!(d0,sc,cfl);M._airfoil_kinetic_build!(sc,kw,d0);M.lab_lines_factor!(L,sc,kw)
        tc=@elapsed M.lab_coarse_build!(C44,sc,kw);M.lab_coarse_build!(C84,sc,kw);M.lab_coarse_build!(C42,sc,kw)
        @printf("CFL %.0e: coarse 4x4 build+LU %.3fs\n",cfl,tc)
        Atrue!(y,x)=(M.lab_fd_jv_fwd!(F4(y),F4(x),sc,backup,base,d0);y)
        z=similar(b)
        cases=(("lines x1",(zz,v)->(M.lab_line_precond!(F4(zz),F4(v),sc,kw,L;sweeps=1);zz)),
               ("lines x2",(zz,v)->(M.lab_line_precond!(F4(zz),F4(v),sc,kw,L;sweeps=2);zz)),
               ("2grid 4x4 V(1,1)",(zz,v)->(M.lab_twogrid_precond!(F4(zz),F4(v),sc,kw,L,C44);zz)),
               ("2grid 4x4 V(0,1)",(zz,v)->(M.lab_twogrid_precond!(F4(zz),F4(v),sc,kw,L,C44;pre=0);zz)),
               ("2grid 12x8 V(1,1)",(zz,v)->(M.lab_twogrid_precond!(F4(zz),F4(v),sc,kw,L,C84);zz)),
               ("2grid 4x2 V(1,1)",(zz,v)->(M.lab_twogrid_precond!(F4(zz),F4(v),sc,kw,L,C42);zz)))
        for (label,P!) in cases
            P!(z,b);tp=@elapsed P!(z,b)
            t=time();x,its,hist=M.lab_gmres(Atrue!,P!,b;tol=5e-2,restart=60,maxit=60);t2=time()-t
            @printf("  %-17s apply %.4fs | true J to 5e-2: its %3d (%.2e) %.2fs\n",label,tp,its,hist[end],t2);flush(stdout)
        end
        if cfl>=1e4
            F=lu(M.lab_sparse(kw,NI,NJ,NIW,NIF));Plu!(zz,v)=(zz.=iperm(F\perm(v));zz)
            t=time();x,its,hist=M.lab_gmres(Atrue!,Plu!,b;tol=5e-2,restart=60,maxit=60);t2=time()-t
            @printf("  %-17s             | true J to 5e-2: its %3d (%.2e) %.2fs\n","exact LU",its,hist[end],t2);flush(stdout)
        end
    end
    for (d,bk) in zip(state,backup);copyto!(d,bk);end
end
e13(LABSTATE[:e11].s,(300.,1e3,1e4,1e5))

