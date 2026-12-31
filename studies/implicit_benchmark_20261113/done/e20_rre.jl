# E20: vector extrapolation (RRE) of the outer iteration, from the same start as E15 (CL error 4.85e-4).
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","twogrid.jl","rans.jl","sequencing.jl","roeblocks.jl","accel.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
function e20(e,variants;nsteps=40,clref=0.679396)
    s=e.s;names=(:rho,:ux,:uy,:T,:tk,:tom,:nut);start=LABSTATE[:e15_start];scale=M.lab_state_scale(s)
    M.LAB_D0_MODE[]=0
    for (label,q,cycle,cfl) in variants
        for (n,v) in zip(names,start);copyto!(getproperty(s,n),v);end
        M.applyBC_ka!(s,Int32(2));M._lab_sst_bc!(s)
        m=M.lab_rans_init(s;cfl,agg=(4,4));t0=time();its=0;xs=Vector{Float64}[]
        for n in 1:nsteps
            r=M.lab_rans_step!(s,m);its+=r.its
            if q>0
                push!(xs,M.lab_state_vec(s));length(xs)>q+2&&popfirst!(xs)
                if n%cycle==0&&length(xs)==q+2
                    x=M.lab_rre(xs,scale);ok=M.lab_state_set!(s,x)
                    cl,cd=M.loads_ka(s)
                    @printf("%-22s step %2d: RRE applied=%s CL=%.6f CLerr %.2e\n",label,n,ok,cl,abs(cl-clref))
                    empty!(xs)
                end
            end
            if n%10==0
                d=M.steady_airfoil_diagnostics_ka(s;corrected_wall_metric=true)
                @printf("%-22s step %2d: CLerr %.2e CDerr %.2e mx %.3e my %.3e k %.3e w %.3e t=%.0fs its/step %.1f\n",label,n,abs(d.cl-clref),abs(d.cd-0.011787),
                    d.flow_l2[2],d.flow_l2[3],d.turb_k_equation_l2,d.turb_omega_equation_l2,time()-t0,its/n)
                flush(stdout)
            end
        end
    end
end
e20(LABSTATE[:e14],(("RRE q=2 every 5",2,5,1e3),("RRE q=3 every 8",3,8,1e3),("RRE q=5 every 10",5,10,1e3)))
