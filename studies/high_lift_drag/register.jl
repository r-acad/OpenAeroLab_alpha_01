let files=[hlfoil,ladfile,exehl,published,joinpath(dirname(published),"SHA256SUMS"),
    joinpath(olda2,"a2_config_20261023.jl"),joinpath(olda2,"a2_config_mb_20261027.jl"),
    joinpath(olda2,"mesh_audit_a2_20261023.out"),joinpath(olda2,"ADDENDA.md"),
    joinpath(docroot,"_records/2026-10-01_naca0012/references/ladson_tm4074_rows_transcribed.txt"),
    joinpath(private_tree,"validation/pbcav_cross_20261210/mesh_pb.jl"),
    joinpath(private_tree,"validation/linear_solver_20261124/wl1_gate.sh"),
    joinpath(private_tree,"validation/linear_solver_20261124/review/launch_gate/shared_gate.sh"),
    joinpath(labroot,"manifests/lowspeed_snapshot_manifest_s1030.toml"),
    here.(["PLAN.md","PLAN_REVIEW.md","RESOLUTION.md","BUILD_REVIEW.md","run.sh","files.jl",
        "register.jl","prepare.jl","worker.jl","observe.jl","admit.jl","seal.jl","lab.toml",
        "lab_mesh.toml","dense.toml","dense_mesh.toml"])...]
    @assert occursin("Accepted",read(here("BUILD_REVIEW.md"),String))
    @assert !any(ispath,[here.(grids)...,here("lab_mesh"),here("dense_mesh"),here("panel")])
    for i in 1:2,d in olddirs(i)
        append!(files,joinpath.(d,["input.toml","result.toml","solver.log","surface_cp.csv"]))
    end
    for root in (joinpath(labroot,"src"),pbsnap,joinpath(public_tree,"third_party/JXfoil"))
        append!(files,filter(f->endswith(f,".jl")||endswith(f,".toml"),treefiles(root)))
    end
    seal("registered",files)
end
