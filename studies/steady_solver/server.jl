# Warm worker: runs each <inbox>/<name>.job (one line: bench.jl's arguments after the tag) as tag <name>, one at a time, with the solver
# already compiled. The inbox is TEMP_DELETEABLE/ss_inbox<WORKER>; outputs go to $OUTROOT/<name>.out and $OUTROOT/<name>/ (never overwritten:
# a used name is refused by bench.jl). live.jl, when present, is included into the solver module before each job (method updates under test).
# Ends when the inbox holds a file STOP.
const BOX = joinpath(@__DIR__, "..", "..", "TEMP_DELETEABLE", "ss_inbox" * get(ENV, "WORKER", "1")); mkpath(BOX)
filter!(p -> p != "@v#.#", LOAD_PATH)
const T_LOAD = time(); include(joinpath(@__DIR__, "pbcav", "src", "pbcav", "PBCav.jl")); using .PBCav
println("worker pid ", getpid(), " threads ", Threads.nthreads()); flush(stdout)
const LIVE = joinpath(@__DIR__, "live.jl"); const LOADED = Dict{String,Float64}()
function run_job(tag, args)
    script = startswith(args[1], "@") ? popfirst!(args)[2:end] : "bench.jl"          # @probe.jl ...: another script of this folder
    empty!(ARGS); append!(ARGS, [tag; args])
    open(joinpath(ENV["OUTROOT"], tag * ".out"), "w") do io
        redirect_stdout(io) do
            redirect_stderr(io) do
                try
                    isfile(LIVE) && Base.include(PBCav, LIVE)
                    M = Module(Symbol("B_", tag))
                    Core.eval(M, :(const P = Main.PBCav; include(f) = Base.include($M, joinpath($(@__DIR__), f))))
                    Base.invokelatest(Base.include, M, joinpath(@__DIR__, script))
                catch e
                    showerror(io, e, catch_backtrace()); println(io, "\nJOB FAILED")
                end
            end
        end
    end
end
while !isfile(joinpath(BOX, "STOP"))
    js = sort(filter(endswith(".job"), readdir(BOX)))
    if isempty(js); sleep(0.3); continue; end
    tag = js[1][1:end-4]; args = String.(split(strip(read(joinpath(BOX, js[1]), String))))
    mv(joinpath(BOX, js[1]), joinpath(BOX, tag * ".run"))
    run_job(tag, args)
    mv(joinpath(BOX, tag * ".run"), joinpath(BOX, tag * ".done"))
end
