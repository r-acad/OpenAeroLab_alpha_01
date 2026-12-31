# E10: the fast coupled step (line-relaxation preconditioner, no LU for the flow) from the saved
# 515-step state; timing breakdown per step and where the k update is largest.
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","rans.jl");Base.include(M,joinpath(LAB,"proto",f));end
using SparseArrays,LinearAlgebra
let sc=LABSTATE[:sc]
    lab_load_state!(sc);lab_set_kappa!(sc,1000.)
    m=M.lab_rans_init(sc;cfl=20.)
    M.lab_rans_march!(sc,m;nsteps=60,cflmax=300.,growth=1.5,budget=400.,sweeps=1,lintol=0.05,maxit=40)
    # where is the k update largest?
    g=sc.g;ir=g+1:g+sc.NI;jr=g+1:g+sc.NJ
    k0=Array(sc.tk[ir,jr]);M.lab_rans_step!(sc,m;sweeps=1);k1=Array(sc.tk[ir,jr])
    rel=abs.(k1.-k0)./max.(abs.(k0),Float64(sc.k_inf),1e-12)
    order=sortperm(vec(rel);rev=true)
    for c in CartesianIndices(rel)[order[1:8]]
        @printf("  dk rel %.3f at i=%d j=%d x=%.4f y=%.5f k0=%.3e k1=%.3e (k_inf %.3e) gammat=%.3f\n",rel[c],c[1],c[2],sc.xc[c],sc.yc[c],k0[c],k1[c],sc.k_inf,sc.gammat[c])
    end
    @printf("cells with dk rel > 0.1: %d, > 0.01: %d of %d\n",count(>(0.1),rel),count(>(0.01),rel),length(rel))
    LABSTATE[:m10]=m
end
