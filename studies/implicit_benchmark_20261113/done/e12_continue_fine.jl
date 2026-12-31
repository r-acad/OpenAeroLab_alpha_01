# E12: continue the cold-start fine level of E11 (same settings) to see where CL settles; save the state.
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","rans.jl","sequencing.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
let e=LABSTATE[:e11]
    M.lab_rans_march!(e.s,e.m;nsteps=160,cflmax=300.,growth=1.5,every=10,label="L1 ",budget=500.,
        stop=row->(println("      six/cold ",round.(row.six./e.ref;sigdigits=3));false))
    mkpath(joinpath(LAB,"results"))
    serialize(joinpath(LAB,"results","e12_state.jls"),(;fields=Dict(string(n)=>Array(getproperty(e.s,n)) for n in (:rho,:ux,:uy,:T,:tk,:tom,:nut,:tnl))))
end
