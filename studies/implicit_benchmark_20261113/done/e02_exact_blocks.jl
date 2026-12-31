# E02: with an EXACT solve of the assembled block operator, how much does one step reduce the true
# steady residual of the saved 515-step state, by block model and CFL? (Diagnostic: sparse LU.)
Base.include(M,joinpath(LAB,"proto","flowlin.jl"))
using SparseArrays,LinearAlgebra
BLAS.set_num_threads(16)
function e02(sc,cases,cfls)
    NI,NJ,NIW,NIF=sc.NI,sc.NJ,sc.NIW,sc.NIF
    state=(sc.rho,sc.ux,sc.uy,sc.T);backup=map(copy,state)
    M._raw_residual_ka!(sc,Int32(2),Int32(1))
    R=map(copy,M._airfoil_residual(sc));l20=M.lab_flow_l2(sc)
    println("base flow_l2 ",l20);flush(stdout)
    d0=similar(sc.dtf);delta=ntuple(_->similar(sc.dtf),4);y=ntuple(_->similar(sc.dtf),4)
    rn=sqrt(sum(sum(abs2,R[k]) for k in 1:4))
    for (label,kwargs) in cases
        kw=M.build_airfoil_kinetic_block_workspace(sc;block_length=64,block_scalar_type=Float64,kwargs...)
        for cfl in cfls
            for (d,b) in zip(state,backup);copyto!(d,b);end
            M._raw_residual_ka!(sc,Int32(2),Int32(1))
            M.lab_d0!(d0,sc,cfl)
            t=time();M._airfoil_kinetic_build!(sc,kw,d0);tb=time()-t
            t=time();A=M.lab_sparse(kw,NI,NJ,NIW,NIF);ts=time()-t
            t=time();F=lu(A);tf=time()-t
            t=time();v=F\M.lab_pack(R);tsol=time()-t
            M.lab_unpack!(delta,v,NI,NJ);M.lab_matvec!(y,delta,sc,kw)
            lin=sqrt(sum(sum(abs2,y[k].-R[k]) for k in 1:4))/rn
            pa=M.lab_physical_alpha(sc,backup,delta,0.2)
            @printf("%s CFL %.0e: build %.2fs sparse %.2fs lu %.2fs solve %.2fs linres %.1e physical_alpha %.3g\n",
                label,cfl,tb,ts,tf,tsol,lin,pa)
            for alpha in (1.,.5,.25,Float64(pa))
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
    for (d,b) in zip(state,backup);copyto!(d,b);end
    nothing
end
let nodes=LABSTATE[:nodes]
    haskey(LABSTATE,:sc)||(LABSTATE[:sc]=lab_solver(nodes;backend=KA.CPU(),T=Float64))
    sc=LABSTATE[:sc];lab_load_state!(sc)
    cases=(("FO-kinetic thin-layer",(fullvisc_block=false,)),
           ("FO-kinetic fullvisc",(fullvisc_block=true,)),
           ("MUSCL-LS fullvisc",(fullvisc_block=true,muscl_block=true,muscl_ls_block=true)))
    e02(sc,cases,(10.,100.,1e4))
end
