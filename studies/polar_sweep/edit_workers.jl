include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const W=joinpath(ARGS[1],"apps","airfoil_web","src","workers")
const HEAD="const CFG = TOML.parsefile(ARGS[1])\n"=>"# In a sweep, lowspeed_host.jl runs this file once per angle in one process: HOST then holds the loaded solver, the input's path and the GPU.
const HOST = isdefined(Main, :LOWSPEED_HOST) ? Main.LOWSPEED_HOST : nothing
leave(code) = HOST === nothing ? exit(code) : throw(HOST.PointDone(code))
const CFG = TOML.parsefile(HOST === nothing ? ARGS[1] : HOST.input[])
"
const LOAD="include(joinpath(@__DIR__, \"..\", \"lowspeed_native_loader.jl\"))\nconst NATIVE_LOAD_CLOCK=time()\nconst NATIVE_LOAD=AirfoilLowSpeedNative.load_native(SNAP)\n"=>
"HOST === nothing && include(joinpath(@__DIR__, \"..\", \"lowspeed_native_loader.jl\"))
HOST === nothing || HOST.snapshot == SNAP || error(\"this process has loaded another solver snapshot: \", HOST.snapshot)
const NATIVE_LOAD_CLOCK=time()
const NATIVE_LOAD=HOST === nothing ? AirfoilLowSpeedNative.load_native(SNAP) : HOST.native_load
"
const SHARED="include(joinpath(@__DIR__, \"..\", \"protocol.jl\")); using .AirfoilWire\ninclude(joinpath(@__DIR__, \"..\", \"full_field_artifact.jl\")); using .FullFieldArtifact\n"=>
"if HOST === nothing
    include(joinpath(@__DIR__, \"..\", \"protocol.jl\")); include(joinpath(@__DIR__, \"..\", \"full_field_artifact.jl\"))
end
using Main.AirfoilWire, Main.FullFieldArtifact
"
const GPU="include(joinpath(@__DIR__, \"..\", \"gpu_lock.jl\"))
const GPU_LOCK = GPU_REQUESTED ? AirfoilGPULock.acquire!(\"output \$(OUT)\") : nothing
GPU_REQUESTED && AirfoilGPULock.gate_wait(() -> PBCav.gpu_gate(\"the app's low-speed worker (PB_BACKEND=cuda)\"))   # waits while a julia process is on the GPU
"=>"HOST === nothing && include(joinpath(@__DIR__, \"..\", \"gpu_lock.jl\"))
const AirfoilGPULock = Main.AirfoilGPULock
const GPU_LOCK = !GPU_REQUESTED ? nothing : HOST === nothing ? AirfoilGPULock.acquire!(\"output \$(OUT)\") : HOST.take_gpu!(\"output \$(OUT) and the sweep's next angles\")
GPU_REQUESTED && HOST === nothing && AirfoilGPULock.gate_wait(() -> PBCav.gpu_gate(\"the app's low-speed worker (PB_BACKEND=cuda)\"))   # waits while a julia process is on the GPU
"
const GRAPH="GPU_REQUESTED && PBCav.pb_graph_backend!("=>"GPU_REQUESTED && HOST === nothing && PBCav.pb_graph_backend!("
const LAST="exit(0)   # the outcome is in result.toml"=>"leave(0)   # the outcome is in result.toml"
const ONLY="    flush(stdout)\n    exit(0)\nend\n"=>"    flush(stdout)\n    leave(0)\nend\n"
for f in ("lowspeed_worker.jl","lowspeed_ch_worker.jl");rep(joinpath(W,f),HEAD,LOAD,SHARED,GPU,GRAPH,LAST,ONLY);end
rep(joinpath(W,"lowspeed_ch_worker.jl"),"    exit(3)\n"=>"    leave(3)\n",
"STREAM === nothing || (include(String(STREAM[\"morph_module\"])); include(String(STREAM[\"quality_module\"])))\n"=>
"if STREAM !== nothing
    isdefined(Main, :MeshStreamlineMorph) || Base.include(Main, String(STREAM[\"morph_module\"]))
    isdefined(Main, :CMeshQualityMetrics) || Base.include(Main, String(STREAM[\"quality_module\"]))
end
","isdefined(Main,:CMeshQualityMetrics) || include(joinpath("=>"isdefined(Main,:CMeshQualityMetrics) || Base.include(Main,joinpath(")
