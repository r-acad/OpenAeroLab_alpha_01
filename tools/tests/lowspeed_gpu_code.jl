# The solver package's GPU variant (apps/airfoil_web/gpu_code, src/lowspeed_native_loader.jl). With the GPU hidden, its two cases run on the CPU:
# it does the plain package's arithmetic, is compiled once and under the GPU lock, and a variant that cannot be compiled leaves the run with the
# plain package. About three minutes. With `gpu`, on the real GPU under the real lock (about five): the second process compiles no solver kernel.
#   julia --startup-file=no tools/tests/lowspeed_gpu_code.jl [gpu]
using Test
const ROOT = dirname(dirname(@__DIR__)); const APP = joinpath(ROOT, "apps", "airfoil_web"); const GPU = "gpu" in ARGS
const PRIVATE = joinpath(get(ENV, "OAL_WORKSPACE_ROOT", dirname(ROOT)), "02_PRIVATE_PROJECT_DEVELOPMENT", "TEMP_DELETEABLE")
const TEMP = mktempdir(isdir(PRIVATE) ? PRIVATE : tempdir(); prefix="g_")          # short: Windows limits the path of the stored programs
const PROBE = joinpath(TEMP, "probe.jl"); const ON_CPU = mkpath(joinpath(TEMP, "gpu_code_on_the_cpu"))
write(joinpath(ON_CPU, "Project.toml"), replace(read(joinpath(APP, "gpu_code", "Project.toml"), String), "gpu_code = true" => "gpu_code = \"cpu\""))
write(PROBE, """
using SHA
filter!(p -> p != "@v#.#", LOAD_PATH)
include(joinpath(ARGS[2], "src", "gpu_lock.jl")); include(joinpath(ARGS[2], "src", "lowspeed_native_loader.jl"))
const LL = AirfoilLowSpeedNative; const MODE = ARGS[3]
MODE == "hidden" && @eval LL (_has_gpu() = true; _gpu_free() = nothing)          # as on a computer with a free GPU
const LOAD = LL.load_native(ARGS[1]; gpu=MODE != "plain"); const P = LOAD.native
const PACKAGE = Base.require(Base.PkgId(Base.UUID(LL.PACKAGE_UUID), LL.PACKAGE_NAME))
println("SWITCHES ", (P.PB_DOT[], P.PB_CPU_LAUNCH[], P.PB_SYNC[], P.PB_GRAPH[] === nothing))
println("HELD ", LOAD.gpu_lock !== nothing, " ", ispath(AirfoilGPULock.LOCK_DIR))
if MODE == "gpu"
    lock = LL.take_lock!(LOAD, "test of the prepared GPU code"); AirfoilGPULock.gate_wait(() -> P.gpu_gate("test of the prepared GPU code"))
    Base.invokelatest(PACKAGE._gpu_sst_workload); C = PACKAGE.CUDA
    ids = [Base.object_build_id(k[1]) for k in keys(C.compiler_cache(C.context())) if k[1] isa Core.CodeInstance]
    println("KERNELS ", length(ids), " ", count(isnothing, ids))
end
const S = Base.invokelatest(PACKAGE._cpu_sst_workload).state
println("STATE ", bytes2hex(sha256(reduce(vcat, [reinterpret(UInt8, vec(Float64.(Array(getfield(S, f))))) for f in P.STATE_FIELDS]))))
println("WORKLOAD ", LOAD.provenance.workload)
println("CUDA ", any(m -> nameof(m) === :CUDA, values(Base.loaded_modules)))
println("HOOK ", LOAD.attach_graphs !== nothing)
println("PATH ", LL.GPU_CODE_ENV in LOAD_PATH)
""")
private_of(name) = joinpath(TEMP, first(name, 1))                                                             # one letter, for the same reason
"A copy of the solver's sources, with its own private folder for compiled code and lock."
function fixture(name)
    for family in ("pbcav", "cmesh"), (dir, _, files) in walkdir(joinpath(ROOT, "solvers", "pbcav_s1030", "src", family)), f in files
        endswith(f, ".jl") || f in ("Project.toml", "Manifest.toml", "LocalPreferences.toml") || continue
        to = joinpath(TEMP, name, relpath(joinpath(dir, f), joinpath(ROOT, "solvers", "pbcav_s1030"))); mkpath(dirname(to)); cp(joinpath(dir, f), to)
    end
    mkpath(joinpath(private_of(name), "TEMP_DELETEABLE")); joinpath(TEMP, name)
end
function probe(snap, mode; code=ON_CPU)
    cmd = `$(joinpath(Sys.BINDIR, Base.julia_exename())) --startup-file=no --threads=2 --project=$(joinpath(snap, "src", "pbcav")) $PROBE $snap $APP $mode`
    out = IOBuffer(); private = private_of(basename(snap)); lock = joinpath(private, "lock"); env = ["LUDWIG_PRIVATE_ROOT" => private]
    mode == "gpu" ? push!(env, "AIRFOIL_GPU_LOCK_DIR" => get(ENV, "AIRFOIL_GPU_LOCK_DIR", joinpath(PRIVATE, "GPU_LOCK.d"))) :
        append!(env, ["CUDA_VISIBLE_DEVICES" => "-1", "AIRFOIL_GPU_LOCK_DIR" => lock, "AIRFOIL_GPU_CODE_ENV" => code])
    p = run(pipeline(ignorestatus(addenv(cmd, env...)); stdout=out, stderr=out))
    text = String(take!(out)); p.exitcode == 0 || println(last(text, 3000))
    get_(key) = (m = match(Regex("(?m)^$key (.*)\$"), text); m === nothing ? "" : String(strip(m[1])))
    stored = sum(((_, _, files),) -> count(endswith(".jls"), files), walkdir(joinpath(private, "TEMP_DELETEABLE")); init=0)
    (ok=p.exitcode == 0, text, state=get_("STATE"), workload=get_("WORKLOAD"), cuda=get_("CUDA"), hook=get_("HOOK"), switches=get_("SWITCHES"), path=get_("PATH"),
     held=get_("HELD"), kernels=parse.(Int, split(get_("KERNELS"))), stored, locked=occursin("GPU_ACQUIRED,", text), lock_left=ispath(lock))
end
if GPU
    snap = fixture("real"); a = probe(snap, "gpu"); b = probe(snap, "gpu")
    println("kernels, of them compiled in the run: ", a.kernels, " ", b.kernels, "; programs on disk ", a.stored, " ", b.stored)
    @testset "the GPU variant on the GPU" begin
        @test a.ok && b.ok && a.workload == b.workload == "gpu_sst_steady_v1"
        @test a.switches == b.switches == "(:chunk, :fixed, :all, true)"
        @test a.held == "true true" && startswith(b.held, "false")                             # the run that compiles keeps the lock
        @test b.kernels[1] > 100 && b.kernels[2] <= 3                                          # all but the library's fill kernels come with the package
        @test a.stored == b.stored == b.kernels[1] - b.kernels[2]                              # and their programs from the disk
        @test !isempty(a.state) && a.state == b.state
    end
else
    good = fixture("good"); broken = fixture("broken"); nogpu = fixture("nogpu"); runs = Dict{String,Any}()
    f = joinpath(broken, "src", "pbcav", "src", "gpu_precompile_workload.jl"); text = read(f, String); hook = "    attach_graphs!()\n    try\n"
    @assert occursin(hook, text); write(f, replace(text, hook => "    error(\"broken on purpose\")\n" * hook))                     # fails inside the cases
    @sync begin
        @async (runs["first"] = probe(good, "hidden"); runs["second"] = probe(good, "hidden"); runs["plain"] = probe(good, "plain"))
        @async (runs["broken"] = probe(broken, "hidden"); runs["again"] = probe(broken, "hidden"))
        @async runs["nogpu"] = probe(nogpu, "hidden"; code=joinpath(APP, "gpu_code"))                                               # the real setting, no GPU
    end
    first_, second, plain, broken_, again, nogpu_ = (runs[k] for k in ("first", "second", "plain", "broken", "again", "nogpu")); fallen = (broken_, again, nogpu_)
    @testset "the solver's GPU variant" begin
        @test all(r -> r.ok, values(runs))
        @test !isempty(plain.state) && all(r -> r.state == plain.state, values(runs))                       # the same arithmetic
        @test first_.workload == second.workload == "gpu_sst_steady_v1 on the CPU" && all(r -> r.workload == "cpu_sst_coupled_v1", (plain, fallen...))
        @test first_.cuda == second.cuda == "true" && plain.cuda == "false"                                 # the plain package never loads CUDA
        @test first_.hook == second.hook == "true" && all(r -> r.hook == "false", (plain, fallen...))
        @test plain.switches == "(:chunk, :fixed, :all, true)" && all(r -> r.switches == plain.switches, values(runs))   # the cases leave no trace in the package
        @test first_.held == "true true" && !second.locked && !plain.locked                                 # compiled once, under the lock, which the run keeps
        @test broken_.locked && broken_.held == "false false" && nogpu_.held == "false false"               # given back when it fails
        @test occursin("broken on purpose", broken_.text) && occursin("needs a working GPU", nogpu_.text)   # the reason is in the log
        @test !again.locked && occursin("an attempt within the last hour failed", again.text)               # not tried again at once
        @test all(r -> occursin("PB GPU CODE: not prepared", r.text) && r.path == "false", fallen) && first_.path == "true" && plain.path == "false"
        @test !any(r -> r.lock_left, values(runs))
        include(joinpath(APP, "src", "lowspeed_native_loader.jl"))
        @test !AirfoilLowSpeedNative._too_deep(tempdir()) && AirfoilLowSpeedNative._too_deep(joinpath(tempdir(), "x"^150)) == Sys.iswindows()
    end
end
rm(TEMP; recursive=true, force=true)
