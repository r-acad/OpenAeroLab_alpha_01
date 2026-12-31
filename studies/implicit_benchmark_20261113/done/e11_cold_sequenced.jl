# E11: (1) SST line solver against the LU version; (2) COLD START with mesh sequencing 4 -> 2 -> 1.
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","rans.jl","sequencing.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
using SparseArrays,LinearAlgebra
function e11_sstcheck(sc)
    lab_load_state!(sc);lab_set_kappa!(sc,1000.)
    m=M.lab_rans_init(sc;cfl=300.);M.lab_d0!(m.d0,sc,300.);@. m.invdt=m.d0/sc.vol
    names=(:tk,:tom,:nut);saved=map(n->copy(getproperty(sc,n)),names)
    t=@elapsed a=M.lab_sst_implicit!(sc,m.sst,m.invdt)
    lu_fields=map(n->copy(getproperty(sc,n)),names)
    for (n,v) in zip(names,saved);copyto!(getproperty(sc,n),v);end
    M.lab_sst_implicit_lines!(sc,m.sst,m.scalar,m.invdt)
    for (n,v) in zip(names,saved);copyto!(getproperty(sc,n),v);end
    t2=@elapsed b=M.lab_sst_implicit_lines!(sc,m.sst,m.scalar,m.invdt;tol=1e-6)
    for (n,ref) in zip(names,lu_fields)
        x=getproperty(sc,n)
        @printf("SST lines vs LU %s: max relative difference %.2e\n",n,maximum(abs.(x.-ref)./max.(abs.(ref),1e-30)))
    end
    @printf("SST step time: LU %.2fs, lines(tol 1e-6) %.2fs, iterations k %d omega %d\n",t,t2,b.kits,b.wits)
    for (n,v) in zip(names,saved);copyto!(getproperty(sc,n),v);end
    t3=@elapsed c=M.lab_sst_implicit_lines!(sc,m.sst,m.scalar,m.invdt;tol=1e-3)
    @printf("SST lines(tol 1e-3) %.2fs, iterations k %d omega %d\n",t3,c.kits,c.wits);flush(stdout)
end
function e11_sequence(nodes;levels=(4,2,1),nsteps=(150,100,120),cflmax=300.,budget=900.)
    prev=nothing;pf=0;t00=time();out=nothing
    for (f,n) in zip(levels,nsteps)
        t0=time();nd=M.lab_coarsen_nodes(nodes,f)
        s=lab_solver(nd;backend=KA.CPU(),T=Float64);lab_set_kappa!(s,1000.)
        d=M.steady_airfoil_diagnostics_ka(s;corrected_wall_metric=true)
        ref=[d.flow_l2...,d.turb_k_equation_l2,d.turb_omega_equation_l2]
        @printf("LEVEL 1/%d: %d x %d = %d cells, setup %.1fs, cold six residuals %s\n",f,nd.NI,nd.NJ,nd.NI*nd.NJ,time()-t0,string(round.(ref;sigdigits=4)))
        prev===nothing||M.lab_prolong!(s,prev,pf÷f)
        m=M.lab_rans_init(s;cfl=prev===nothing ? 5. : 20.)
        M.lab_rans_march!(s,m;nsteps=n,cflmax,growth=1.5,every=5,label="L$f ",budget=budget-(time()-t00),
            stop=row->(println("      six/cold ",round.(row.six./ref;sigdigits=3));false))
        @printf("LEVEL 1/%d done: %.1fs level, %.1fs total\n",f,time()-t0,time()-t00);flush(stdout)
        prev=s;pf=f;out=(;s,m,ref)
    end
    out
end
let nodes=LABSTATE[:nodes]
    e11_sstcheck(LABSTATE[:sc])
    LABSTATE[:e11]=e11_sequence(nodes)
end
