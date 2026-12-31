# E21: full cold-start sequence in the warm worker (no startup cost): Roe blocks, two-grid, RRE.
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","twogrid.jl","roeblocks.jl","accel.jl","rans.jl","sequencing.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
include(joinpath(LAB,"proto","drive.jl"))
let out=joinpath(LAB,"results","e21");mkpath(out)
    M.LAB_D0_MODE[]=0
    mk(nd)=(s=lab_solver(nd;backend=KA.CPU(),T=Float64);lab_set_kappa!(s,1000.);s)
    r=lab_cold_run(LABSTATE[:nodes],mk;outdir=out)
    LABSTATE[:e21]=r
    open(io->TOML.print(io,r.summary;sorted=true),joinpath(out,"summary.toml"),"w")
    println("SUMMARY solve ",round(r.summary["solve_seconds"];digits=1),"s CL=",r.summary["final_CL"]," CD=",r.summary["final_CD"],
        " six/cold=",round.(r.summary["final_six_over_cold"];sigdigits=3)," mass=",r.summary["final_mass_imbalance"])
    println("reference (long run E08): CL=0.679396 CD=0.011787")
end
