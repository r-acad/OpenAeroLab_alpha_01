# E23: cost per unit of convergence on the fine level: linear tolerance and CFL cap, with RRE(3,8) and Roe blocks.
# Same start as E15 (CL error 4.85e-4). Reference: lintol 0.05, CFL 1000 -> CL error 2.7e-6 after 40 steps in 93 s.
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","twogrid.jl","roeblocks.jl","accel.jl","rans.jl","sequencing.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
function e23(s,variants;nsteps=40,clref=0.679396,q=3,cycle=8)
    names=(:rho,:ux,:uy,:T,:tk,:tom,:nut);start=LABSTATE[:e15_start];scale=M.lab_state_scale(s)
    M.LAB_D0_MODE[]=0
    for (label,cfl,kw) in variants
        for (n,v) in zip(names,start);copyto!(getproperty(s,n),v);end
        M.applyBC_ka!(s,Int32(2));M._lab_sst_bc!(s)
        m=M.lab_rans_init(s;cfl,agg=(4,4));t0=time();its=0;xs=Vector{Float64}[]
        for n in 1:nsteps
            r=M.lab_rans_step!(s,m;blocks=:roe,delta=0.3,kw...);its+=r.its
            push!(xs,M.lab_state_vec(s));length(xs)>q+2&&popfirst!(xs)
            if n%cycle==0&&length(xs)==q+2
                M.lab_state_set!(s,M.lab_rre(xs,scale));empty!(xs)
            end
            if n%10==0
                d=M.steady_airfoil_diagnostics_ka(s;corrected_wall_metric=true)
                @printf("%-30s step %2d: CLerr %.2e CDerr %.2e mx %.2e my %.2e k %.2e t=%.0fs its/step %.1f\n",label,n,abs(d.cl-clref),abs(d.cd-0.011787),
                    d.flow_l2[2],d.flow_l2[3],d.turb_k_equation_l2,time()-t0,its/n)
                flush(stdout)
            end
        end
    end
end
e23(LABSTATE[:e21].s,(("lintol 0.05 CFL 1000 (ref)",1e3,(;lintol=0.05)),("lintol 0.2 CFL 1000",1e3,(;lintol=0.2)),
    ("lintol 0.2 CFL 3000",3e3,(;lintol=0.2)),("lintol 0.3 CFL 10000",1e4,(;lintol=0.3,maxit=60)),
    ("lintol 0.2 CFL 1000 V(0,1)",1e3,(;lintol=0.2,pre=0,post=1))))
