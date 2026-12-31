# E14: COLD START, mesh sequencing 4 -> 2 -> 1 with the two-level preconditioner, CFL cap 1000.
# Each level stops when CL and CD are stable over 20 steps. CSV per level in results/e14_L<f>.csv.
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","twogrid.jl","rans.jl","sequencing.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
using SparseArrays,LinearAlgebra
function e14(nodes;levels=(4,2,1),nsteps=(300,200,150),cflmax=(1e3,1e3,1e3),load_tol=(1e-4,1e-4,1e-4),tag="e14")
    prev=nothing;pf=0;t00=time();out=nothing;mkpath(joinpath(LAB,"results"))
    for (k,f) in enumerate(levels)
        t0=time();nd=M.lab_coarsen_nodes(nodes,f)
        s=lab_solver(nd;backend=KA.CPU(),T=Float64);lab_set_kappa!(s,1000.)
        d=M.steady_airfoil_diagnostics_ka(s;corrected_wall_metric=true)
        ref=[d.flow_l2...,d.turb_k_equation_l2,d.turb_omega_equation_l2]
        prev===nothing||M.lab_prolong!(s,prev,pf÷f)
        m=M.lab_rans_init(s;cfl=prev===nothing ? 5. : 20.,agg=(4÷f,4÷f))
        @printf("LEVEL 1/%d: %d x %d = %d cells, setup %.1fs\n",f,nd.NI,nd.NJ,nd.NI*nd.NJ,time()-t0)
        r=M.lab_rans_march!(s,m;nsteps=nsteps[k],cflmax=cflmax[k],growth=1.5,every=10,label="L$f ",ref,
            load_tol=load_tol[k],csv=joinpath(LAB,"results","$(tag)_L$f.csv"))
        cl,cd=M.loads_ka(s)
        @printf("LEVEL 1/%d done: converged=%s steps=%d, %.1fs level, %.1fs total, CL=%.6f CD=%.6f (reference 0.679396 / 0.011787 on the fine mesh)\n",
            f,r.converged,r.steps,time()-t0,time()-t00,cl,cd);flush(stdout)
        prev=s;pf=f;out=(;s,m,ref)
    end
    out
end
LABSTATE[:e14]=e14(LABSTATE[:nodes])
