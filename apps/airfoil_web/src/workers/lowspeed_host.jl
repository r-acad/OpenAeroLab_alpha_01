# =====================================================================================================================
# lowspeed_host.jl -- one process for all angles of a low-speed sweep.
#
#   julia --startup-file=no --threads=8 --project=<snapshot>/src/pbcav lowspeed_host.jl <snapshot> [gpu]
#
# Starting Julia, loading the solver and CUDA and compiling the kernels takes longer than most angles. This process does it
# once; with `gpu` it loads the solver with its GPU code compiled (lowspeed_native_loader.jl). It reads requests from its standard input, one line each,
#   RUN <tab> <worker file> <tab> <input.toml>
# and runs the worker file (lowspeed_worker.jl or lowspeed_ch_worker.jl) in a module of its own: the statements, inputs and
# outputs of a single run. After each it prints "POINT_DONE,<code>": 0, the worker's own exit code, or 1 after an error, whose
# text is printed as Julia prints an uncaught one. The app then starts a new process for the next angle.
# The GPU lock is taken when the first worker asks for it and kept until this process ends (gpu_lock.jl releases it at exit):
# the solver's GPU gate refuses a process that already uses the GPU. The app ends the process between two angles once it has
# held the lock for LOWSPEED_HOST_HOLD seconds (lowspeed_backend.jl), so that other GPU work gets its turn.
# =====================================================================================================================
const HOST_SNAPSHOT = normpath(ARGS[1])
filter!(p -> p != "@v#.#", LOAD_PATH)
include(joinpath(@__DIR__, "..", "lowspeed_native_loader.jl"))
include(joinpath(@__DIR__, "..", "protocol.jl"))
include(joinpath(@__DIR__, "..", "full_field_artifact.jl"))
include(joinpath(@__DIR__, "..", "gpu_lock.jl"))
using KernelAbstractions

"What a worker throws instead of ending the process."
struct PointDone <: Exception
    code::Int
end
const NATIVE = AirfoilLowSpeedNative.load_native(HOST_SNAPSHOT; gpu="gpu" in ARGS[2:end])
const GPU_LOCK_HELD = Ref{Any}(nothing)
"The first request takes the lock, passes the solver's gate and loads CUDA; later ones find it done."
function take_gpu!(what)
    GPU_LOCK_HELD[] === nothing || return GPU_LOCK_HELD[]
    lock = AirfoilLowSpeedNative.take_lock!(NATIVE, what)          # held already if the solver's GPU code was compiled here
    AirfoilGPULock.gate_wait(() -> NATIVE.native.gpu_gate("the app's low-speed worker (PB_BACKEND=cuda)"))
    @eval Main using CUDA
    Base.invokelatest() do
        CUDA = Main.CUDA
        CUDA.functional() && AirfoilLowSpeedNative.attach_graphs!(NATIVE, CUDA)
    end
    GPU_LOCK_HELD[] = lock
end
# what the workers take from here (their HOST)
const LOWSPEED_HOST = (snapshot=HOST_SNAPSHOT, native_load=NATIVE, input=Ref(""), take_gpu! = take_gpu!, PointDone=PointDone)

"Free the GPU memory of a finished point: its module stays loaded, and its constants would keep every array."
function free_point!(M::Module)
    isdefined(Main, :CUDA) || return
    CUDA = Main.CUDA; seen = Base.IdSet{Any}()
    function visit(x, depth)
        (depth > 12 || x === nothing || x isa Union{Number,AbstractString,Symbol,Function,Module,Type}) && return
        x isa CUDA.CuArray && return (CUDA.unsafe_free!(x); nothing)
        x isa Array && isbitstype(eltype(x)) && return
        ismutable(x) && (x in seen ? (return) : push!(seen, x))
        if x isa AbstractDict; foreach(v -> visit(v, depth + 1), values(x))
        elseif x isa Union{Array,Tuple}; for i in eachindex(x); isassigned_(x, i) && visit(x[i], depth + 1); end
        else; for i in 1:nfields(x); isdefined(x, i) && visit(getfield(x, i), depth + 1); end
        end
        nothing
    end
    CUDA.synchronize()
    for n in (:st, :w, :bc, :MESH, :R, :LIVE_LW); isdefined(M, n) && visit(getglobal(M, n), 0); end
    GC.gc(true); CUDA.reclaim()
    nothing
end
isassigned_(x::Tuple, i) = true
isassigned_(x::Array, i) = isassigned(x, i)

"Run one point; the exit code it would have had as a process of its own."
function run_point(n::Integer, worker::AbstractString, input::AbstractString)
    LOWSPEED_HOST.input[] = input
    M = Module(Symbol("Point_", n))
    Core.eval(M, :(include(f) = Base.include($M, f)))
    code = try
        Base.invokelatest(Base.include, M, worker); 0
    catch err
        e = err; while e isa LoadError; e = e.error; end
        e isa PointDone ? e.code : (println("ERROR: ", sprint(showerror, e)); Base.show_backtrace(stdout, catch_backtrace()); println(); 1)
    end
    try; Base.invokelatest(free_point!, M); catch err; println("GPU memory of the point not freed: ", sprint(showerror, err)); end
    code
end

println("HOST_READY"); flush(stdout)
let n = 0
    for line in eachline(stdin)
        q = split(line, '\t'); length(q) == 3 && q[1] == "RUN" || continue
        code = run_point(n += 1, String(q[2]), String(q[3]))
        println("POINT_DONE,", code); flush(stdout)
        code == 0 || break
    end
end
