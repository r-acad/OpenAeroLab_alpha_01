# Airfoil Lab's GPU runs take the split line solver.   edit_app_split.jl <repo>
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const A=joinpath(ARGS[1],"apps","airfoil_web","src")
rep(joinpath(A,"lowspeed","lowspeed_backend.jl"),
"PB_LINE_SOLVER=pcr, PB_DOT=tree, PB_CPU_LAUNCH=fixed; the preconditioner"=>"PB_DOT=tree, PB_CPU_LAUNCH=fixed) and PB_LINE_SOLVER=pcr_split in place of its pcr (23 Dec 2026: lines of more than 512 cells\nsolved in interleaved parts; the same loads, faster on fine meshes); the preconditioner",
"Float32 forms are\ngated by the snapshot, knobs.jl SPEED_GATED_F32). The worker"=>"Float32 forms are\ngated by the snapshot, knobs.jl SPEED_GATED_F32. The worker",
"(\"PB_BACKEND\"=>\"cuda\", \"PB_SPEED\"=>\"auto\", \"PB_CPU_LAUNCH\"=>\"fixed\")"=>"(\"PB_BACKEND\"=>\"cuda\", \"PB_SPEED\"=>\"auto\", \"PB_CPU_LAUNCH\"=>\"fixed\", \"PB_LINE_SOLVER\"=>\"pcr_split\")")
for f in ("lowspeed_worker.jl","lowspeed_ch_worker.jl")
    rep(joinpath(A,"workers",f),"PB_CPL_GS=cgs2, PB_LINE_SOLVER=pcr, PB_DOT=tree, the\n"=>"PB_CPL_GS=cgs2, PB_DOT=tree; the input names PB_LINE_SOLVER=pcr_split; the\n")
end
rep(joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav","src","gpu_precompile_workload.jl"),"\"PB_SPEED\"=>\"auto\", \"PB_CPU_LAUNCH\"=>\"fixed\", \"PB_CPL_AU\""=>"\"PB_SPEED\"=>\"auto\", \"PB_CPU_LAUNCH\"=>\"fixed\", \"PB_LINE_SOLVER\"=>\"pcr_split\", \"PB_CPL_AU\"")
