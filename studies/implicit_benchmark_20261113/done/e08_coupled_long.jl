# E08: continue the segregated coupled march (flow Newton + implicit SST) from the state E07 left, to see
# the asymptotic convergence rate. History -> results/e08_history.csv, final state -> results/e08_state.jls.
for f in ("flowlin.jl","krylov.jl","march.jl","sst_implicit.jl");Base.include(M,joinpath(LAB,"proto",f));end
using SparseArrays,LinearAlgebra
function e08(sc,nsteps;cfl=1e3,budget=1500.,refactor=10,sst_inner=1)
    mkpath(joinpath(LAB,"results"))
    m=M.lab_march_init(sc;cfl);c=M.lab_sst_init(sc);t0=time()
    invdt=similar(sc.dtf)
    open(joinpath(LAB,"results","e08_history.csv"),"w") do io
        println(io,"step,seconds,cfl,its,rho,mx,my,E,k,omega,dk,dw,mass,CL,CD")
        for n in 1:nsteps
            r=M.lab_flow_step!(sc,m;mode=:newton,lintol=0.05,maxit=30,refactor)
            @. invdt=m.d0/sc.vol
            t=nothing
            for _ in 1:sst_inner;t=M.lab_sst_implicit!(sc,c,invdt);end
            d=M.steady_airfoil_diagnostics_ka(sc;corrected_wall_metric=true)
            six=[d.flow_l2...,d.turb_k_equation_l2,d.turb_omega_equation_l2]
            println(io,join((n,time()-t0,r.cfl,r.its,six...,t.dkmax,t.dwmax,d.normalized_mass_imbalance,d.cl,d.cd),','));flush(io)
            @printf("%3d t=%6.1f its=%2d a=%.2f six=%s dk=%.1e dw=%.1e mass=%.1e CL=%.6f CD=%.6f\n",n,time()-t0,
                r.its,r.alpha,string(round.(six;sigdigits=3)),t.dkmax,t.dwmax,d.normalized_mass_imbalance,d.cl,d.cd)
            flush(stdout)
            time()-t0>budget&&break
        end
    end
    serialize(joinpath(LAB,"results","e08_state.jls"),(;fields=Dict(string(n)=>Array(getproperty(sc,n)) for n in (:rho,:ux,:uy,:T,:tk,:tom,:nut,:tnl))))
    nothing
end
e08(LABSTATE[:sc],300)
