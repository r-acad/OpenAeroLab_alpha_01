# The app takes the mesh's own preconditioner factor in the steady mode (24 Dec 2026), and its tests.   edit_c24_app.jl <repo>
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const R=ARGS[1]
rep(joinpath(R,"apps/airfoil_web/src/lowspeed/lowspeed_backend.jl"),
"(\"PB_MARCH\"=>\"steady\", \"PB_CPL_AU\"=>\"0.95\", \"PB_CPL_RESTART\"=>\"60\")" => "(\"PB_MARCH\"=>\"steady\", \"PB_CPL_AU\"=>\"mesh\", \"PB_CPL_RESTART\"=>\"60\")",
"are the same, and so are the loads.\"\"\"" => "are the same, and so are the loads.\nPB_CPL_AU=mesh: the preconditioner's factor follows the cell size (simplec_factor); lowspeed_cpl_au sets a number instead.\"\"\"")
rep(joinpath(R,"tools/tests/lowspeed_steady_mode.jl"),"steady[\"knobs\"][\"PB_CPL_AU\"] == \"0.95\"" => "steady[\"knobs\"][\"PB_CPL_AU\"] == \"mesh\"")
rep(joinpath(R,"tools/tests/rans_acceleration.jl"),
"(Dict{String,Any}(\"lowspeed_topology\"=>\"sharp\"),60,\"0.95\")" => "(Dict{String,Any}(\"lowspeed_topology\"=>\"sharp\"),60,\"mesh\")",
"(Dict{String,Any}(\"lowspeed_topology\"=>\"ch_native\"),60,\"0.95\")" => "(Dict{String,Any}(\"lowspeed_topology\"=>\"ch_native\"),60,\"mesh\")",
"\"gurney_mode\"=>\"lower\"),60,\"0.95\")" => "\"gurney_mode\"=>\"lower\"),60,\"mesh\")",
"(Dict{String,Any}(),60,\"0.95\")" => "(Dict{String,Any}(),60,\"mesh\")")
