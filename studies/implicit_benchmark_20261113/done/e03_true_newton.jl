# E03: (a) where does the steady residual of the saved state sit? (b) does a TRUE Newton step
# (central-FD Jv, GMRES preconditioned by the exact LU of the MUSCL-LS block matrix) reduce it?
Base.include(M,joinpath(LAB,"proto","flowlin.jl"))
Base.include(M,joinpath(LAB,"proto","krylov.jl"))
using SparseArrays,LinearAlgebra
function e03_localize(sc,nodes)
    M._raw_residual_ka!(sc,Int32(2),Int32(1))
    xc=Array(sc.xc);yc=Array(sc.yc);vol=Array(sc.vol)
    for (name,a) in (("rho",sc.dc_r),("mx",sc.dc_mx),("my",sc.dc_my),("E",sc.dc_e))
        pv=abs2.(Array(a)./vol);raw=abs2.(Array(a))
        order=sortperm(vec(pv);rev=true);tot=sum(pv)
        top=CartesianIndices(pv)[order[1:5]]
        @printf("%s: per-volume^2 share top10 %.3f top100 %.3f top1000 %.3f; raw^2 share of same top1000 %.3f\n",name,
            sum(pv[order[1:10]])/tot,sum(pv[order[1:100]])/tot,sum(pv[order[1:1000]])/tot,sum(raw[order[1:1000]])/sum(raw))
        for c in top
            @printf("    i=%d j=%d x=%.5f y=%.5f vol=%.2e R/V=%.3e\n",c[1],c[2],xc[c],yc[c],vol[c],Array(a)[c]/vol[c])
        end
        ro=sortperm(vec(raw);rev=true);c=CartesianIndices(raw)[ro[1]]
        @printf("    raw max at i=%d j=%d x=%.5f y=%.5f; raw^2 share top100 %.3f top1000 %.3f\n",c[1],c[2],xc[c],yc[c],
            sum(raw[ro[1:100]])/sum(raw),sum(raw[ro[1:1000]])/sum(raw))
    end
    println("NIW=",sc.NIW," NIF=",sc.NIF," TE columns i=",sc.NIW,"..",sc.NIW+1," and ",sc.NIW+sc.NIF,"..",sc.NIW+sc.NIF+1)
    flush(stdout)
end
function e03_newton(sc,cfls)
    NI,NJ,NIW,NIF=sc.NI,sc.NJ,sc.NIW,sc.NIF
    state=(sc.rho,sc.ux,sc.uy,sc.T);backup=map(copy,state)
    M._raw_residual_ka!(sc,Int32(2),Int32(1))
    R=map(copy,M._airfoil_residual(sc));l20=M.lab_flow_l2(sc);b=M.lab_pack(R)
    d0=similar(sc.dtf);tv=ntuple(_->similar(sc.dtf),4);to=ntuple(_->similar(sc.dtf),4);delta=ntuple(_->similar(sc.dtf),4)
    kw=M.build_airfoil_kinetic_block_workspace(sc;block_length=64,block_scalar_type=Float64,
        fullvisc_block=true,muscl_block=true,muscl_ls_block=true)
    for cfl in cfls
        for (d,bk) in zip(state,backup);copyto!(d,bk);end
        M._raw_residual_ka!(sc,Int32(2),Int32(1))
        M.lab_d0!(d0,sc,cfl);M._airfoil_kinetic_build!(sc,kw,d0)
        F=lu(M.lab_sparse(kw,NI,NJ,NIW,NIF))
        A!(y,x)=(M.lab_unpack!(tv,x,NI,NJ);M.lab_fd_jv!(to,tv,sc,backup,d0);y.=M.lab_pack(to);y)
        P!(z,v)=(z.=F\v;z)
        # model mismatch: || (A_block - A_true) * A_block^-1 R || / ||R||
        z=F\b;y=similar(b);A!(y,z)
        @printf("CFL %.0e: block-solution true linear residual |R - A_true*delta|/|R| = %.3f\n",cfl,norm(b.-y)/norm(b))
        t=time();x,its,hist=M.lab_gmres(A!,P!,b;tol=1e-2,restart=60,maxit=120);tg=time()-t
        @printf("    GMRES(LU-preconditioned) its %d final %.2e time %.1fs; history every 10: %s\n",its,hist[end],tg,
            string(round.(hist[1:10:end];sigdigits=3)))
        M.lab_unpack!(delta,x,NI,NJ)
        pa=M.lab_physical_alpha(sc,backup,delta,0.2)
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
    for (d,bk) in zip(state,backup);copyto!(d,bk);end
    nothing
end
let sc=LABSTATE[:sc]
    lab_load_state!(sc)
    e03_localize(sc,LABSTATE[:nodes])
    e03_newton(sc,(10.,100.,1e4))
end
