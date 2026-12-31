# E17: where does the slowly converging mode live? Difference of the state over 10 baseline steps (CFL 1000).
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","twogrid.jl","rans.jl","sequencing.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
let e=LABSTATE[:e14],s=e.s
    names=(:rho,:ux,:uy,:T,:tk,:tom,:nut);start=LABSTATE[:e15_start]
    M.LAB_D0_MODE[]=0
    for (n,v) in zip(names,start);copyto!(getproperty(s,n),v);end
    M.applyBC_ka!(s,Int32(2));M._lab_sst_bc!(s)
    m=M.lab_rans_init(s;cfl=1e3,agg=(4,4))
    for _ in 1:5;M.lab_rans_step!(s,m);end
    g=s.g;ir=g+1:g+s.NI;jr=g+1:g+s.NJ
    snap=map(n->Array(getproperty(s,n)[ir,jr]),names)
    for _ in 1:10;M.lab_rans_step!(s,m);end
    now=map(n->Array(getproperty(s,n)[ir,jr]),names)
    U=hypot(Float64(s.uxi),Float64(s.uyi));xc=Array(s.xc);yc=Array(s.yc);vol=Array(s.vol);NI,NJ,NIW,NIF=s.NI,s.NJ,s.NIW,s.NIF
    du=hypot.(now[2].-snap[2],now[3].-snap[3])./U
    dr=abs.(now[1].-snap[1])./Float64(s.rho_inf)
    dnut=abs.(now[7].-snap[7])./Float64(s.nu_lam)
    for (label,a) in (("|du|/Uinf",du),("|drho|/rho_inf",dr),("|dnut|/nu",dnut))
        order=sortperm(vec(a);rev=true)
        @printf("%s: max %.3e, L2 %.3e, volume-weighted L2 %.3e\n",label,maximum(a),sqrt(sum(abs2,a)/length(a)),sqrt(sum(abs2.(a).*vol)/sum(vol)))
        for c in CartesianIndices(a)[order[1:6]]
            @printf("    %.3e at i=%d j=%d x=%.4f y=%.5f\n",a[c],c[1],c[2],xc[c],yc[c])
        end
        # share of the squared change by region
        tot=sum(abs2,a)
        wall=sum(abs2,a[NIW+1:NIW+NIF,1:40])/tot;outer=sum(abs2,a[NIW+1:NIW+NIF,41:NJ])/tot
        wake_near=sum(abs2,a[vcat(NIW-63:NIW,NIW+NIF+1:NIW+NIF+64),:])/tot
        wake_far=sum(abs2,a[vcat(1:NIW-64,NIW+NIF+65:NI),:])/tot
        @printf("    share: foil j<=40 %.2f, foil j>40 %.2f, near wake (64 columns) %.2f, far wake %.2f\n",wall,outer,wake_near,wake_far)
        # by j band over all columns
        bands=((1,10),(11,25),(26,40),(41,60),(61,80),(81,NJ))
        println("    share by j band ",join(["$(b[1])-$(b[2]): "*string(round(sum(abs2,a[:,b[1]:b[2]])/tot;digits=3)) for b in bands],", "))
    end
    # typical pseudo time steps by j band (median over foil columns), in chord flow times c/U
    M.lab_d0!(m.d0,s,1e3);dtau=vol./Array(m.d0).*U
    println("median pseudo-time step (chords travelled at Uinf) at CFL 1000 by j: ",
        join(["j=$j: "*string(round(median(dtau[NIW+1:NIW+NIF,j]);sigdigits=2)) for j in (1,10,20,30,40,50,60,80,100,NJ)],", "))
    println("y extent of mesh: ",extrema(yc),"  x extent: ",extrema(xc))
end
