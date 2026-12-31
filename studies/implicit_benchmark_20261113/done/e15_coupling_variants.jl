# E15: what limits the asymptotic rate? From the E14 fine state (CL 0.6789), 30 steps of each variant.
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","twogrid.jl","rans.jl","sequencing.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
function e15(e,variants;nsteps=30,clref=0.679396)
    s=e.s;names=(:rho,:ux,:uy,:T,:tk,:tom,:nut)
    haskey(LABSTATE,:e15_start)||(LABSTATE[:e15_start]=map(n->copy(getproperty(s,n)),names))
    start=LABSTATE[:e15_start]
    for (label,kw) in variants
        for (n,v) in zip(names,start);copyto!(getproperty(s,n),v);end
        M.applyBC_ka!(s,Int32(2));M._lab_sst_bc!(s)
        m=M.lab_rans_init(s;cfl=get(kw,:cfl,1e3),agg=(4,4));t0=time()
        kws=Base.structdiff(kw,(;cfl=0.))
        d=M.steady_airfoil_diagnostics_ka(s;corrected_wall_metric=true)
        @printf("%-28s step  0: CLerr %.2e mx %.3e my %.3e k %.3e w %.3e\n",label,abs(d.cl-clref),d.flow_l2[2],d.flow_l2[3],d.turb_k_equation_l2,d.turb_omega_equation_l2)
        its=0
        for n in 1:nsteps
            r=M.lab_rans_step!(s,m;kws...);its+=r.its
            if n%10==0
                d=M.steady_airfoil_diagnostics_ka(s;corrected_wall_metric=true)
                @printf("%-28s step %2d: CLerr %.2e mx %.3e my %.3e k %.3e w %.3e  CL=%.6f CD=%.6f t=%.0fs its/step %.1f\n",label,n,abs(d.cl-clref),
                    d.flow_l2[2],d.flow_l2[3],d.turb_k_equation_l2,d.turb_omega_equation_l2,d.cl,d.cd,time()-t0,its/n)
                flush(stdout)
            end
        end
    end
end
e15(LABSTATE[:e14],(("A baseline",(;)),("B sst_inner=3",(;sst_inner=3)),("C turb_ratio=100",(;turb_ratio=100.)),
    ("D inner=3 ratio=100",(;sst_inner=3,turb_ratio=100.)),("E cfl=3000",(;cfl=3e3)),("F lintol=0.01",(;lintol=0.01,maxit=60))))
