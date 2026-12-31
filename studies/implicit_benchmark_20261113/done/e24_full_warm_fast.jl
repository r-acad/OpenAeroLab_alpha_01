# E24: full cold-start sequence in the warm worker with the fast settings: CFL cap 1e4, linear tolerance 0.3.
for f in ("flowlin.jl","krylov.jl","march.jl","linesolve.jl","sst_implicit.jl","sst_lines.jl","twogrid.jl","roeblocks.jl","accel.jl","rans.jl","sequencing.jl")
    Base.include(M,joinpath(LAB,"proto",f))
end
include(joinpath(LAB,"proto","drive.jl"))
let out=joinpath(LAB,"results","e24");mkpath(out)
    M.LAB_D0_MODE[]=0
    mk(nd)=(s=lab_solver(nd;backend=KA.CPU(),T=Float64);lab_set_kappa!(s,1000.);s)
    r=lab_cold_run(LABSTATE[:nodes],mk;outdir=out,cflmax=(1e4,1e4,1e4),lintol=0.3,maxit=60,
        load_tol=(1e-3,3e-4,1e-4),window=(10,15,20),nsteps=(120,120,160),every=5)
    LABSTATE[:e24]=r
    open(io->TOML.print(io,r.summary;sorted=true),joinpath(out,"summary.toml"),"w")
    println("SUMMARY solve ",round(r.summary["solve_seconds"];digits=1),"s CL=",r.summary["final_CL"]," CD=",r.summary["final_CD"],
        " six/cold=",round.(r.summary["final_six_over_cold"];sigdigits=3)," mass=",r.summary["final_mass_imbalance"])
end
