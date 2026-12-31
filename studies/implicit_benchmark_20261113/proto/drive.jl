# Prototype (private): cold-start driver = mesh sequencing + implicit coupled march on each level.
# Included into Main (uses lab helper `make_solver` passed in). Returns the fine solver and a summary Dict.
function lab_cold_run(nodes,make_solver;levels=(4,2,1),nsteps=(120,120,160),cflmax=(1e3,1e3,1e3),
        load_tol=(1e-3,3e-4,1e-4),window=(10,15,20),rre=(3,8),blocks=:roe,delta=0.3,outdir=nothing,every=10,
        lintol=0.05,maxit=40,quiet=false)
    prev=nothing;pf=0;t00=time();out=nothing;summary=Dict{String,Any}();lv=Any[]
    for (k,f) in enumerate(levels)
        t0=time();nd=M.lab_coarsen_nodes(nodes,f)
        s=make_solver(nd)
        d=M.steady_airfoil_diagnostics_ka(s;corrected_wall_metric=true)
        ref=[d.flow_l2...,d.turb_k_equation_l2,d.turb_omega_equation_l2]
        prev===nothing||M.lab_prolong!(s,prev,pf÷f)
        m=M.lab_rans_init(s;cfl=prev===nothing ? 5. : 20.,agg=(4÷f,4÷f))
        setup=time()-t0
        quiet||@printf("LEVEL 1/%d: %d x %d = %d cells, setup %.1fs\n",f,nd.NI,nd.NJ,nd.NI*nd.NJ,setup)
        r=M.lab_rans_march!(s,m;nsteps=nsteps[k],cflmax=cflmax[k],growth=1.5,every,label="L$f ",ref,quiet,
            load_tol=load_tol[k],window=window[k],rre,blocks,delta,lintol,maxit,
            csv=outdir===nothing ? nothing : joinpath(outdir,"history_L$f.csv"))
        cl,cd=M.loads_ka(s)
        quiet||@printf("LEVEL 1/%d done: loads stable=%s, %d steps, %d extrapolations, %.1fs level, %.1fs total, CL=%.6f CD=%.6f\n",
            f,r.converged,r.steps,r.extrapolations,time()-t0,time()-t00,cl,cd)
        flush(stdout)
        push!(lv,Dict("coarsening"=>f,"cells"=>nd.NI*nd.NJ,"steps"=>r.steps,"loads_stable"=>r.converged,
            "extrapolations"=>r.extrapolations,"seconds"=>time()-t0,"setup_seconds"=>setup,"CL"=>Float64(cl),"CD"=>Float64(cd),
            "cold_reference_six"=>ref))
        prev=s;pf=f;out=(;s,m,ref)
    end
    d=M.steady_airfoil_diagnostics_ka(out.s;corrected_wall_metric=true)
    six=[d.flow_l2...,d.turb_k_equation_l2,d.turb_omega_equation_l2]
    summary["levels"]=lv;summary["solve_seconds"]=time()-t00
    summary["final_six_residuals"]=six;summary["final_six_over_cold"]=six./out.ref
    summary["final_CL"]=Float64(d.cl);summary["final_CD"]=Float64(d.cd)
    summary["final_mass_imbalance"]=d.normalized_mass_imbalance
    summary["final_omega_wall_constraint"]=d.turb_omega_wall_constraint_relative_linf
    (;s=out.s,m=out.m,ref=out.ref,summary)
end
