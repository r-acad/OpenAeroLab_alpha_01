# Write registered.sha256: this study's code and texts, HL1's inputs that it uses, the worker and the solver source.
include("common.jl")
check_sealed()
p=here2("registered.sha256");ispath(p) && error("already registered")
own=[here2(f) for f in ("PLAN.md","PLAN_REVIEW.md","common.jl","choose_test.jl","probe.jl","march.jl","read.jl","read_lib.jl","read_c.jl","read_test.jl","register.jl","run.sh")]
prev=[hl1(f) for f in ("dense.toml","lab.toml","files.jl","admit.jl","metric.jl","dense.out","lab.out","dense_mesh.out","lab_mesh.out",
    "dense_mesh/mesh_result.toml","lab_mesh/mesh_result.toml","lab/result.toml","dense/result.toml","lab/surface_cp.csv","lab/loads_history.csv",
    "dense/loads_history.csv","dense/rejection_history.csv","lab/rejection_history.csv","lab/state_checkpoint.jls","dense/state_checkpoint.jls")]
app=[joinpath(LABSRC,f) for f in ("workers/lowspeed_worker.jl","lowspeed_native_loader.jl","gpu_lock.jl","protocol.jl","full_field_artifact.jl","server.jl","engineering/fidelity.jl")]
lad=joinpath(PUB,"apps","airfoil_web","data","references","naca0012_ladson.dat")
snap=joinpath(PUB,"solvers","pbcav_s1030")
sol=[joinpath(d,f) for (d,_,fs) in walkdir(snap) for f in fs if endswith(f,".jl")||endswith(f,".toml")||endswith(f,".dat")]
open(p,"w") do io
    for f in sort(unique(normpath.([own;prev;app;lad;sol])))
        println(io,sha(f)," *",replace(relpath(f,S2),'\\'=>'/'))
    end
end
println(length(readlines(p))," files, ",sha(p))
