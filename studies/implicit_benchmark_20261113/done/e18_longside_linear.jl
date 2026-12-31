# E18: with the long-side pseudo-time step (mode 1), is the linear difficulty the two-level preconditioner
# or the first-order/second-order mismatch? GMRES on the true Jacobian with exact LU vs two-grid variants.
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","twogrid.jl","rans.jl","sequencing.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
using SparseArrays,LinearAlgebra
function e18(sc,cases)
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
        M.LAB_D0_MODE[]=mode
        M.lab_d0!(d0,sc,cfl);M._airfoil_kinetic_build!(sc,kw,d0);M.lab_lines_factor!(L,sc,kw);M.lab_coarse_build!(C,sc,kw)
        F=lu(M.lab_sparse(kw,NI,NJ,NIW,NIF))
        Atrue!(y,x)=(M.lab_fd_jv_fwd!(F4(y),F4(x),sc,backup,base,d0);y)
        Afo!(y,x)=(M.lab_matvec!(F4(y),F4(x),sc,kw);y)
        pcs=(("exact LU",(zz,v)->(zz.=iperm(F\perm(v));zz)),
             ("2grid V(1,1)",(zz,v)->(M.lab_twogrid_precond!(F4(zz),F4(v),sc,kw,L,C);zz)),
             ("2grid V(2,2)",(zz,v)->(M.lab_twogrid_precond!(F4(zz),F4(v),sc,kw,L,C;pre=2,post=2);zz)),
             ("lines x2",(zz,v)->(M.lab_line_precond!(F4(zz),F4(v),sc,kw,L;sweeps=2);zz)))
        @printf("mode %d CFL %.0e\n",mode,cfl)
        for (label,P!) in pcs
            x,its,hist=M.lab_gmres(Atrue!,P!,b;tol=5e-2,restart=80,maxit=80)
            x2,its2,hist2=label=="exact LU" ? (0,0,[0.0]) : M.lab_gmres(Afo!,P!,b;tol=1e-2,restart=80,maxit=80)
            @printf("  %-13s true J to 5e-2: its %3d (%.2e) | FO system to 1e-2: its %3d (%.2e)\n",label,its,hist[end],its2,hist2[end]);flush(stdout)
        end
    end
    M.LAB_D0_MODE[]=0
    for (d,bk) in zip(state,backup);copyto!(d,bk);end
end
e18(LABSTATE[:e14].s,((1,30.),(1,100.),(1,300.),(1,1000.),(0,3000.)))
