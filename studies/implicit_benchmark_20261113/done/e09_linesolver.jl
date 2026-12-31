# E09: quality and cost of the alternating zebra line relaxation as a preconditioner, against the exact LU,
# on the first-order block system and on the true Jacobian system (saved 515-step state, unlimited recon).
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl");Base.include(M,joinpath(LAB,"proto",f));end
using SparseArrays,LinearAlgebra
function e09(sc,cfls)
    NI,NJ,NIW,NIF=sc.NI,sc.NJ,sc.NIW,sc.NIF;n=NI*NJ
    state=(sc.rho,sc.ux,sc.uy,sc.T);backup=map(copy,state)
    M._raw_residual_ka!(sc,Int32(2),Int32(1))
    for (b,d) in zip(backup,state);copyto!(b,d);end
    base=map(copy,M._airfoil_residual(sc))
    b=vcat(vec.(base)...);d0=similar(sc.dtf)
    kw=M.build_airfoil_kinetic_block_workspace(sc;block_length=64,block_scalar_type=Float64,fullvisc_block=true)
    L=M.lab_lines_init(sc,kw);F4(v)=M.lab_fields(v,NI,NJ)
    println("j-line colours ",L.njcolor)
    perm(v)=vec(permutedims(reshape(v,NI,NJ,4),(3,1,2)));iperm(v)=vec(permutedims(reshape(v,4,NI,NJ),(2,3,1)))
    for cfl in cfls
        M.lab_d0!(d0,sc,cfl);t=time();M._airfoil_kinetic_build!(sc,kw,d0);tb=time()-t
        t=time();M.lab_lines_factor!(L,sc,kw);tf=time()-t
        t=time();F=lu(M.lab_sparse(kw,NI,NJ,NIW,NIF));tlu=time()-t
        @printf("CFL %.0e: block build %.3fs, line factor %.3fs, sparse+LU %.2fs\n",cfl,tb,tf,tlu)
        Afo!(y,x)=(M.lab_matvec!(F4(y),F4(x),sc,kw);y)
        Atrue!(y,x)=(M.lab_fd_jv_fwd!(F4(y),F4(x),sc,backup,base,d0);y)
        Plu!(z,v)=(z.=iperm(F\perm(v));z)
        z=similar(b)
        tlus=@elapsed Plu!(z,b)
        for (label,sweeps,dirs) in (("j x1",1,:j),("ji x1",1,:ji),("ji x2",2,:ji),("ji x4",4,:ji))
            P!(zz,v)=(M.lab_line_precond!(F4(zz),F4(v),sc,kw,L;sweeps,directions=dirs);zz)
            P!(z,b);tp=@elapsed P!(z,b)
            t=time();x,its,hist=M.lab_gmres(Afo!,P!,b;tol=1e-2,restart=60,maxit=120);t1=time()-t
            t=time();x,its2,hist2=M.lab_gmres(Atrue!,P!,b;tol=5e-2,restart=60,maxit=120);t2=time()-t
            @printf("  line %-6s apply %.4fs | FO system to 1e-2: its %3d (%.2e) %.2fs | true J to 5e-2: its %3d (%.2e) %.2fs\n",
                label,tp,its,hist[end],t1,its2,hist2[end],t2)
            flush(stdout)
        end
        t=time();x,its2,hist2=M.lab_gmres(Atrue!,Plu!,b;tol=5e-2,restart=60,maxit=120);t2=time()-t
        @printf("  exact LU    apply %.4fs | true J to 5e-2: its %3d (%.2e) %.2fs\n",tlus,its2,hist2[end],t2)
        flush(stdout)
    end
    for (d,bk) in zip(state,backup);copyto!(d,bk);end
end
let nodes=deserialize(SAVED_MESH)
    haskey(LABSTATE,:sc)||(LABSTATE[:nodes]=nodes;LABSTATE[:sc]=lab_solver(nodes;backend=KA.CPU(),T=Float64))
    sc=LABSTATE[:sc];lab_load_state!(sc);lab_set_kappa!(sc,1000.)
    e09(sc,(100.,1000.))
end
