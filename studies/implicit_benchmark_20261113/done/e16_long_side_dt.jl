# E16: pseudo-time step from the LONG cell side (mode 1) against the short side (mode 0), same start as E15.
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","twogrid.jl","rans.jl","sequencing.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
function e16(e,variants;nsteps=30,clref=0.679396)
    s=e.s;names=(:rho,:ux,:uy,:T,:tk,:tom,:nut);start=LABSTATE[:e15_start]
    for (label,mode,kw) in variants
        M.LAB_D0_MODE[]=mode
        for (n,v) in zip(names,start);copyto!(getproperty(s,n),v);end
        M.applyBC_ka!(s,Int32(2));M._lab_sst_bc!(s)
        m=M.lab_rans_init(s;cfl=kw.cfl,agg=(4,4));t0=time();its=0
        kws=Base.structdiff(kw,(;cfl=0.))
        for n in 1:nsteps
            r=M.lab_rans_step!(s,m;kws...);its+=r.its
            r.ok&&r.alpha>=0.99||@printf("%-26s step %2d: alpha %.3f ok %s\n",label,n,r.alpha,r.ok)
            if n%10==0
                d=M.steady_airfoil_diagnostics_ka(s;corrected_wall_metric=true)
                @printf("%-26s step %2d: CLerr %.2e mx %.3e my %.3e k %.3e w %.3e  CL=%.6f CD=%.6f t=%.0fs its/step %.1f\n",label,n,abs(d.cl-clref),
                    d.flow_l2[2],d.flow_l2[3],d.turb_k_equation_l2,d.turb_omega_equation_l2,d.cl,d.cd,time()-t0,its/n)
                flush(stdout)
            end
        end
    end
    M.LAB_D0_MODE[]=0
end
e16(LABSTATE[:e14],(("long side CFL 10",1,(;cfl=10.)),("long side CFL 30",1,(;cfl=30.)),("long side CFL 100",1,(;cfl=100.,maxit=60)),
    ("long side CFL 300",1,(;cfl=300.,maxit=60))))
