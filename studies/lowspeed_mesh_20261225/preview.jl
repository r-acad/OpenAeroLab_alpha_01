# preview.jl <repo> <section> <alpha> <standard|fine> <out dir> [flap height]: "Create mesh" of Airfoil Lab, through its own worker
const R=ARGS[1];include(joinpath(R,"apps","airfoil_web","src","backends","cfd_backend.jl"));const B=CFDBackend
out=mkpath(ARGS[5]);fl=Dict{String,Any}("reynolds"=>3e6,"alpha_deg"=>parse(Float64,ARGS[3]),"lowspeed_topology"=>"ch_native","lowspeed_resolution"=>ARGS[4])
length(ARGS)>5 && merge!(fl,Dict("gurney_height"=>parse(Float64,ARGS[6]),"gurney_mode"=>"lower"))
t=time();m=B.preview_lowspeed_ch_mesh("",fl,out;source=Dict{String,Any}("kind"=>"naca4","id"=>ARGS[2]));q=m.mesh
println(ARGS[2]," ",ARGS[4]," cells ",q["total_cells"]," checks passed ",q["quality_passed"]," ",q["quality_failures"]," app set passed ",m.metadata["app_mesh_audit"]["air_reference_gates"]["passed"]," ",round(time()-t;digits=1)," s")
println.(filter(l->occursin("REFINE",l),readlines(joinpath(out,"lowspeed_mesh.log"))))
