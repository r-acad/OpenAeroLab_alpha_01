# E04: is the non-smooth limiter what makes Newton steps useless? Same true-Newton test as E03 with the
# Venkatakrishnan smoothing coefficient K = 0.05 (production), 1 and 1000 (effectively unlimited).
Base.include(M,joinpath(LAB,"proto","flowlin.jl"))
Base.include(M,joinpath(LAB,"proto","krylov.jl"))
using SparseArrays,LinearAlgebra
function lab_set_kappa!(s,kappa)
    w=M._AIRFOIL_MUSCL[s]
    M._AIRFOIL_MUSCL[s]=M.AirfoilMUSCLWorkspace(w.geometry,w.states,w.theta,w.status,w.limiter,Float32(kappa),w.previous_recon)
    nothing
end
function e04(sc,kappas,cfls)
    NI,NJ,NIW,NIF=sc.NI,sc.NJ,sc.NIW,sc.NIF
    state=(sc.rho,sc.ux,sc.uy,sc.T);backup=map(copy,state)
    d0=similar(sc.dtf);tv=ntuple(_->similar(sc.dtf),4);to=ntuple(_->similar(sc.dtf),4);delta=ntuple(_->similar(sc.dtf),4)
    for kappa in kappas
        lab_set_kappa!(sc,kappa)
        kw=M.build_airfoil_kinetic_block_workspace(sc;block_length=64,block_scalar_type=Float64,
            fullvisc_block=true,muscl_block=true,muscl_ls_block=true)
        for (d,bk) in zip(state,backup);copyto!(d,bk);end
        M._raw_residual_ka!(sc,Int32(2),Int32(1))
        R=map(copy,M._airfoil_residual(sc));l20=M.lab_flow_l2(sc);b=M.lab_pack(R)
        th=M._AIRFOIL_MUSCL[sc].theta
        @printf("K=%g: base flow_l2 %s; limiter theta<0.99 in %.1f%% of cells, <0.5 in %.1f%%\n",kappa,
            string(round.(l20;sigdigits=4)),100*count(<(0.99),th)/length(th),100*count(<(0.5),th)/length(th))
        for cfl in cfls
            for (d,bk) in zip(state,backup);copyto!(d,bk);end
            M._raw_residual_ka!(sc,Int32(2),Int32(1))
            M.lab_d0!(d0,sc,cfl);M._airfoil_kinetic_build!(sc,kw,d0)
            F=lu(M.lab_sparse(kw,NI,NJ,NIW,NIF))
            A!(y,x)=(M.lab_unpack!(tv,x,NI,NJ);M.lab_fd_jv!(to,tv,sc,backup,d0);y.=M.lab_pack(to);y)
            P!(z,v)=(z.=F\v;z)
            x,its,hist=M.lab_gmres(A!,P!,b;tol=1e-2,restart=60,maxit=60)
            M.lab_unpack!(delta,x,NI,NJ)
            pa=M.lab_physical_alpha(sc,backup,delta,0.2)
            @printf("  CFL %.0e: first-iteration (block-only) linear residual %.3f, GMRES its %d final %.2e, physical alpha %.3g\n",
                cfl,hist[2],its,hist[end],pa)
            for alpha in (1.,.5,.25,.05)
                M.lab_trial!(sc,backup,delta,alpha)
                if M._airfoil_physical_state(state...)
                    M._raw_residual_ka!(sc,Int32(2),Int32(1))
                    @printf("    alpha %.3g  R/R0 per equation %s\n",alpha,string(round.(M.lab_flow_l2(sc)./l20;sigdigits=4)))
                else
                    @printf("    alpha %.3g  unphysical state\n",alpha)
                end
            end
            flush(stdout)
        end
    end
    for (d,bk) in zip(state,backup);copyto!(d,bk);end
    lab_set_kappa!(sc,0.05)
    nothing
end
let sc=LABSTATE[:sc]
    lab_load_state!(sc)
    e04(sc,(0.05,1.,1000.),(10.,100.,1000.))
end
