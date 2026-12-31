# E07: (1) the implicit SST operator reproduces the public raw k/omega residuals; (2) coupled march
# (flow Newton step + implicit SST step) from the saved 515-step state, unlimited reconstruction.
for f in ("flowlin.jl","krylov.jl","march.jl","sst_implicit.jl");Base.include(M,joinpath(LAB,"proto",f));end
using SparseArrays,LinearAlgebra
function lab_set_kappa!(s,kappa)
    w=M._AIRFOIL_MUSCL[s]
    M._AIRFOIL_MUSCL[s]=M.AirfoilMUSCLWorkspace(w.geometry,w.states,w.theta,w.status,w.limiter,Float32(kappa),w.previous_recon)
    nothing
end
function e07_check(sc)
    c=M.lab_sst_init(sc);NI,NJ,NIW,NIF,g=sc.NI,sc.NJ,sc.NIW,sc.NIF,sc.g
    M.applyBC_ka!(sc,Int32(2));M._lab_sst_bc!(sc)
    M._k_lab_sst_coeffs!(sc.backend)(c.akW,c.akE,c.akS,c.akN,c.awW,c.awE,c.awS,c.awN,c.dk,c.sk,c.dw,c.sw,c.sf2,
        sc.tk,sc.tom,sc.nut,sc.rho,sc.T,sc.ux,sc.uy,sc.xc,sc.yc,sc.Six,sc.Siy,sc.Sjx,sc.Sjy,sc.vol,sc.wdist,sc.gammat,
        sc.nu_lam,sc.rho_inf,sc.suth,sc.air_sutherland,Int32(NI),Int32(NJ),Int32(NIW),Int32(NIF),Int32(g),Int32(1);ndrange=(NI,NJ))
    mine_k=zeros(NI,NJ);mine_w=zeros(NI,NJ)
    for j in 1:NJ,i in 1:NI
        ia=i+g;ja=j+g;k0=sc.tk[ia,ja];w0=sc.tom[ia,ja]
        mine_k[i,j]=c.dk[i,j]*k0-c.sk[i,j]-(c.akW[i,j]*(sc.tk[ia-1,ja]-k0)+c.akE[i,j]*(sc.tk[ia+1,ja]-k0)+
            c.akS[i,j]*(sc.tk[ia,ja-1]-k0)+c.akN[i,j]*(sc.tk[ia,ja+1]-k0))
        mine_w[i,j]=c.dw[i,j]*w0-c.sw[i,j]-(c.awW[i,j]*(sc.tom[ia-1,ja]-w0)+c.awE[i,j]*(sc.tom[ia+1,ja]-w0)+
            c.awS[i,j]*(sc.tom[ia,ja-1]-w0)+c.awN[i,j]*(sc.tom[ia,ja+1]-w0))
    end
    M.prepare_dt_ka!(sc,.45f0)
    eq=M.sst_step_ka!(sc;corrected_wall_metric=true,raw_equations=true)
    ir=g+1:g+NI;jr=g+1:g+NJ
    pk=Array(eq.k[ir,jr]);pw=Array(eq.omega_all_transport[ir,jr])
    @printf("SST operator check: k max|diff| %.3e (max|ref| %.3e); omega max|diff| %.3e (max|ref| %.3e)\n",
        maximum(abs,mine_k.-pk),maximum(abs,pk),maximum(abs,mine_w.-pw),maximum(abs,pw))
    flush(stdout)
end
function e07_march(sc,nsteps;cfl0=20.,cflmax=1e3,growth=1.5,budget=420.,turb_ratio=1.0,nut_relax=1.0,refactor=3)
    m=M.lab_march_init(sc;cfl=cfl0);c=M.lab_sst_init(sc);t0=time()
    d=M.steady_airfoil_diagnostics_ka(sc;corrected_wall_metric=true)
    ref=[d.flow_l2...,d.turb_k_equation_l2,d.turb_omega_equation_l2]
    println("reference six residuals ",round.(ref;sigdigits=4))
    invdt=similar(sc.dtf)
    for n in 1:nsteps
        r=M.lab_flow_step!(sc,m;mode=:newton,lintol=0.05,maxit=30,refactor)
        @. invdt=m.d0/sc.vol/turb_ratio
        t=M.lab_sst_implicit!(sc,c,invdt;nut_relax)
        d=M.steady_airfoil_diagnostics_ka(sc;corrected_wall_metric=true)
        six=[d.flow_l2...,d.turb_k_equation_l2,d.turb_omega_equation_l2]./ref
        @printf("%3d t=%6.1f cfl=%7.1f its=%2d lin=%.1e a=%.2f  six/ref=%s dk=%.2e dw=%.2e mass=%.1e CL=%.5f CD=%.5f\n",n,time()-t0,r.cfl,
            r.its,r.lin,r.alpha,string(round.(six;sigdigits=3)),t.dkmax,t.dwmax,d.normalized_mass_imbalance,d.cl,d.cd)
        flush(stdout)
        m.cfl=r.ok&&r.alpha>=0.99 ? min(cflmax,m.cfl*growth) : max(1.,m.cfl*(r.ok ? max(0.5,r.alpha) : 0.25))
        time()-t0>budget&&break
    end
    m
end
let sc=LABSTATE[:sc]
    lab_load_state!(sc);lab_set_kappa!(sc,1000.)
    e07_check(sc)
    lab_load_state!(sc)
    e07_march(sc,200)
end
