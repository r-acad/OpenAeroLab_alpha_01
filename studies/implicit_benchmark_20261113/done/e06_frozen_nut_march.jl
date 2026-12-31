# E06: flow-only march from the saved 515-step state with the eddy viscosity FROZEN and unlimited
# reconstruction. Does the pseudo-transient Newton / defect-correction march converge the flow equations?
for f in ("flowlin.jl","krylov.jl","march.jl");Base.include(M,joinpath(LAB,"proto",f));end
using SparseArrays,LinearAlgebra
function lab_set_kappa!(s,kappa)
    w=M._AIRFOIL_MUSCL[s]
    M._AIRFOIL_MUSCL[s]=M.AirfoilMUSCLWorkspace(w.geometry,w.states,w.theta,w.status,w.limiter,Float32(kappa),w.previous_recon)
    nothing
end
function e06(sc,mode,nsteps;cfl0=20.,cflmax=1e4,growth=1.5,budget=150.)
    lab_load_state!(sc);lab_set_kappa!(sc,1000.)
    m=M.lab_march_init(sc;cfl=cfl0);t0=time();first=nothing
    for n in 1:nsteps
        r=M.lab_flow_step!(sc,m;mode,lintol=0.05,maxit=40,refactor=5)
        first===nothing&&(first=r.l2)
        @printf("%s %3d t=%6.1f cfl=%8.1f its=%2d lin=%.1e alpha=%.3f ok=%d  R/R0=%s  CL=%.5f CD=%.5f\n",mode,r.it,time()-t0,r.cfl,
            r.its,r.lin,r.alpha,r.ok,string(round.(r.l2./first;sigdigits=3)),r.cl,r.cd)
        flush(stdout)
        m.cfl=r.ok&&r.alpha>=0.99 ? min(cflmax,m.cfl*growth) : max(1.,m.cfl*(r.ok ? max(0.5,r.alpha) : 0.25))
        time()-t0>budget&&break
    end
    m
end
let sc=LABSTATE[:sc]
    LABSTATE[:e06_newton]=e06(sc,:newton,200).history
    LABSTATE[:e06_dc]=e06(sc,:dc,200).history
end
