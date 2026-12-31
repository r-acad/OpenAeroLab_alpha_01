# Several GPU cases in one process and under ONE hold of the shared GPU lock (the solver's GPU gate refuses a process that already
# has a GPU context, so a warm worker cannot take the lock again). Runs TEMP_DELETEABLE/ss_gpu<N>/<tag>.job in name order (one line:
# bench.jl's arguments after the tag), new files included, until none is left for 15 s or the hold reaches 25 minutes; then releases.
const BOX=joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","ss_gpu"*ENV["WORKER"]);filter!(p->p!="@v#.#",LOAD_PATH)
include(joinpath(@__DIR__,"pbcav","src","pbcav","PBCav.jl"));using .PBCav
const PUBG=normpath(joinpath(@__DIR__,"..","..","..","01_PUBLIC_PROJECT_REPOSITORY"))
const LOADED=Dict{String,Float64}();const T_LOAD=time()          # live.jl
println("worker pid ",getpid()," threads ",Threads.nthreads());flush(stdout)
include(joinpath(PUBG,"apps","airfoil_web","src","gpu_lock.jl"))
function run_jobs()
    t0=time();idle=time()
    while time()-t0<1500 && time()-idle<15 && !isfile(joinpath(BOX,"STOP"))
        js=sort(filter(endswith(".job"),readdir(BOX)));isempty(js) && (sleep(0.3);continue)
        tag=js[1][1:end-4];args=String.(split(strip(read(joinpath(BOX,js[1]),String))));mv(joinpath(BOX,js[1]),joinpath(BOX,tag*".run"))
        empty!(ARGS);append!(ARGS,[tag;args])
        open(joinpath(ENV["OUTROOT"],tag*".out"),"w") do io
            redirect_stdout(io) do;redirect_stderr(io) do
                try
                    isfile(joinpath(@__DIR__,"live.jl")) && Base.include(PBCav,joinpath(@__DIR__,"live.jl"))       # steady_march.jl again, if changed
                    M=Module(Symbol("B_",tag));Core.eval(M,:(const P=Main.PBCav;include(f)=Base.include($M,joinpath($(@__DIR__),f))))
                    Base.invokelatest(Base.include,M,joinpath(@__DIR__,"bench.jl"))
                catch e;showerror(io,e,catch_backtrace());println(io,"\nJOB FAILED");end
            end;end
        end
        mv(joinpath(BOX,tag*".run"),joinpath(BOX,tag*".done"));idle=time()
    end
end
const HELD=AirfoilGPULock.acquire!("steady solver benchmark batch $(ENV["WORKER"])")
try
    AirfoilGPULock.gate_wait(()->PBCav.gpu_gate("steady solver benchmark batch"))
    @eval using CUDA
    CUDA.functional() || error("no functional GPU")
    @eval const GPU_HELD=true            # setup.jl: the lock is held and CUDA loaded here
    Base.invokelatest(PBCav.pb_graph_backend!,f->Base.invokelatest(CUDA.capture,f),CUDA.instantiate,CUDA.launch)
    Base.invokelatest(run_jobs)
finally
    AirfoilGPULock.release!(HELD);println("released");flush(stdout)
end
