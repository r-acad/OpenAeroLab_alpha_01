# E05: unlimited reconstruction (K=1000). First-order kinetic block matrix, exact LU:
# (a) one defect-correction step, (b) true Newton step by GMRES on the central-FD Jacobian preconditioned by that LU.
Base.include(M,joinpath(LAB,"proto","flowlin.jl"))
Base.include(M,joinpath(LAB,"proto","krylov.jl"))
using SparseArrays,LinearAlgebra
function lab_set_kappa!(s,kappa)
    w=M._AIRFOIL_MUSCL[s]
    M._AIRFOIL_MUSCL[s]=M.AirfoilMUSCLWorkspace(w.geometry,w.states,w.theta,w.status,w.limiter,Float32(kappa),w.previous_recon)
    nothing
end
function e05(sc,cfls)
    NI,NJ,NIW,NIF=sc.NI,sc.NJ,sc.NIW,sc.NIF
    state=(sc.rho,sc.ux,sc.uy,sc.T);backup=map(copy,state)
    d0=similar(sc.dtf);tv=ntuple(_->similar(sc.dtf),4);to=ntuple(_->similar(sc.dtf),4);delta=ntuple(_->similar(sc.dtf),4)
    kw=M.build_airfoil_kinetic_block_workspace(sc;block_length=64,block_scalar_type=Float64,fullvisc_block=true)
    M._raw_residual_ka!(sc,Int32(2),Int32(1))
    R=map(copy,M._airfoil_residual(sc));l20=M.lab_flow_l2(sc);b=M.lab_pack(R)
    println("base flow_l2 ",round.(l20;sigdigits=4))
    function trials(x,label)
        M.lab_unpack!(delta,x,NI,NJ)
        pa=M.lab_physical_alpha(sc,backup,delta,0.2)
        for alpha in (1.,.5,.25)
            M.lab_trial!(sc,backup,delta,alpha)
            if M._airfoil_physical_state(state...)
                M._raw_residual_ka!(sc,Int32(2),Int32(1))
                @printf("    %s alpha %.3g (physical alpha %.3g)  R/R0 %s\n",label,alpha,pa,string(round.(M.lab_flow_l2(sc)./l20;sigdigits=4)))
            else
                @printf("    %s alpha %.3g  unphysical state\n",label,alpha)
            end
        end
    end
    for cfl in cfls
        for (d,bk) in zip(state,backup);copyto!(d,bk);end
        M._raw_residual_ka!(sc,Int32(2),Int32(1))
        M.lab_d0!(d0,sc,cfl);M._airfoil_kinetic_build!(sc,kw,d0)
        F=lu(M.lab_sparse(kw,NI,NJ,NIW,NIF))
        A!(y,x)=(M.lab_unpack!(tv,x,NI,NJ);M.lab_fd_jv!(to,tv,sc,backup,d0);y.=M.lab_pack(to);y)
        P!(z,v)=(z.=F\v;z)
        z=F\b;y=similar(b);A!(y,z)
        @printf("CFL %.0e: defect-correction step, true linear residual %.3f\n",cfl,norm(b.-y)/norm(b))
        trials(z,"DC    ")
        t=time();x,its,hist=M.lab_gmres(A!,P!,b;tol=1e-2,restart=80,maxit=80)
        @printf("  Newton: GMRES its %d final %.2e (%.1fs) history/10 %s\n",its,hist[end],time()-t,string(round.(hist[1:10:end];sigdigits=3)))
        trials(x,"Newton")
        flush(stdout)
    end
    for (d,bk) in zip(state,backup);copyto!(d,bk);end
    nothing
end
let sc=LABSTATE[:sc]
    lab_load_state!(sc);lab_set_kappa!(sc,1000.)
    e05(sc,(10.,100.,1000.))
end
