include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const S=joinpath(ARGS[1],"apps","airfoil_web","src");const LS=joinpath(S,"lowspeed","lowspeed_backend.jl");const CH=joinpath(S,"lowspeed","lowspeed_ch_backend.jl");const B=joinpath(S,"backends","cfd_backend.jl")
rep(LS,"\"\"\"Create mesh for the low-speed backend: the worker builds"=>"\"\"\"
One process for the angles of a sweep (workers/lowspeed_host.jl), so that Julia, the solver, CUDA and the compiled kernels are loaded once.
It is started by the first angle that needs it, replaced after a failed angle, and ended between two angles once it is older than
LOWSPEED_HOST_HOLD seconds, because it keeps the shared GPU lock. A test's own worker (AIRFOIL_LOWSPEED_WORKER, AIRFOIL_LOWSPEED_CH_WORKER)
always runs in a process per angle.
\"\"\"
mutable struct LowspeedSweep
    process::Any; owned::Any; input::Any; output::Any; snapshot::String; started::Float64
    LowspeedSweep() = new(nothing, nothing, nothing, nothing, \"\", 0.0)
end
const LOWSPEED_HOST_HOLD = 1200.0
lowspeed_host_path() = normpath(joinpath(@__DIR__, \"..\", \"workers\", \"lowspeed_host.jl\"))
_lowspeed_sweep(backend, alphas) = backend == \"lowspeed\" && length(alphas) > 1 &&
    !haskey(ENV, \"AIRFOIL_LOWSPEED_WORKER\") && !haskey(ENV, \"AIRFOIL_LOWSPEED_CH_WORKER\") ? LowspeedSweep() : nothing

\"The sweep's process, ready for the next angle.\"
function sweep_process!(s::LowspeedSweep, snap::AbstractString)
    s.process !== nothing && (!process_running(s.process) || s.snapshot != snap || time() - s.started > LOWSPEED_HOST_HOLD) && close_sweep!(s)
    s.process === nothing || return s
    cmd = _lowspeed_cmd(snap, snap); cmd = Cmd(Cmd([cmd.exec[1:end-2]; lowspeed_host_path(); String(snap)]); env=cmd.env)
    s.input = Pipe(); s.output = Pipe(); s.snapshot = String(snap); s.started = time()
    s.process = run(pipeline(AirfoilJobControl.process_command(cmd); stdin=s.input, stdout=s.output, stderr=s.output); wait=false)
    s.owned = AirfoilJobControl.track!(s.process)
    close(s.input.out); close(s.output.in)          # this process writes requests and reads the answers; EOF must reach both sides
    s
end

\"End the sweep's process (idempotent). Closing its input lets it finish by itself and release the GPU lock.\"
function close_sweep!(s::LowspeedSweep; grace::Real=20.0)
    s.process === nothing && return nothing
    p = s.process; pid = try getpid(p) catch; -1 end
    try close(s.input) catch end
    drain = @async try; read(s.output); catch; end
    timedwait(() -> !process_running(p), AirfoilJobControl.requested() ? 0.0 : Float64(grace); pollint=0.1)
    AirfoilJobControl.finish!(s.owned); wait(p); wait(drain)
    pid > 0 && AirfoilGPULock.release_if_pid!(pid)
    s.process = nothing
    nothing
end
close_sweep!(::Nothing) = nothing

\"\"\"Create mesh for the low-speed backend: the worker builds",
"warmdir=nothing; warm_required::Bool=false)\n    flow=_lowspeed_resolve_flow("=>"warmdir=nothing; warm_required::Bool=false, sweep=nothing)\n    flow=_lowspeed_resolve_flow(",
"progress, log, warmdir; warm_required)   # C+H path"=>"progress, log, warmdir; warm_required, sweep)   # C+H path",
"                      residual_kind=\"PBCav steady residual (momentum, rho U^2/c per unit volume)\")\n    ok &&"=>"                      residual_kind=\"PBCav steady residual (momentum, rho U^2/c per unit volume)\", sweep=sweep === nothing ? nothing : (sweep, snap))\n    ok &&")
rep(CH,"warmdir=nothing; warm_required::Bool=false)\n"=>"warmdir=nothing; warm_required::Bool=false, sweep=nothing)\n",
"                      residual_kind=\"PBCav steady residual (momentum, rho U^2/c per unit volume)\")\n    ok &&"=>"                      residual_kind=\"PBCav steady residual (momentum, rho U^2/c per unit volume)\", sweep=sweep === nothing ? nothing : (sweep, snap))\n    ok &&")
rep(B,"                      every_history_row::Bool=false)
    AirfoilJobControl.check_cancelled()
    open(log_path, \"w\") do io
        output = Pipe()
        proc = run(pipeline(AirfoilJobControl.process_command(cmd); stdout=output, stderr=output); wait=false)
        owned = AirfoilJobControl.track!(proc)
        reader = nothing
        wpid = getpid(proc)
        try
        close(output.in)  # Only the child writes; EOF must reach the reader.
"=>"                      every_history_row::Bool=false, sweep=nothing)
    AirfoilJobControl.check_cancelled()
    # sweep = (LowspeedSweep, snapshot): the command's worker file and input run in the sweep's process, which stays for the next angle.
    host = sweep === nothing ? nothing : sweep_process!(sweep...)
    open(log_path, \"w\") do io
        output = host === nothing ? Pipe() : host.output
        proc = host === nothing ? run(pipeline(AirfoilJobControl.process_command(cmd); stdout=output, stderr=output); wait=false) : host.process
        owned = host === nothing ? AirfoilJobControl.track!(proc) : host.owned
        reader = nothing
        point_code = Ref(-1)          # the sweep's process answers each angle with POINT_DONE,<code>
        wpid = getpid(proc)
        try
        if host === nothing
            close(output.in)  # Only the child writes; EOF must reach the reader.
        else
            println(host.input, join((\"RUN\", cmd.exec[end-1], cmd.exec[end]), '\\t')); flush(host.input)
        end
",
"            for line in eachline(output)
                println(io, line)
"=>"            for line in eachline(output)
                if host !== nothing
                    line == \"HOST_READY\" && continue
                    startswith(line, \"POINT_DONE,\") && (point_code[] = something(tryparse(Int, line[12:end]), 1); break)
                end
                println(io, line)
",
"        while process_running(proc)
            sleep(1)
            if time()-heartbeat >= 10
                ev = Dict{String,Any}(\"event\"=>\"running\", \"backend\"=>backend, \"alpha_deg\"=>alpha,
                              \"elapsed_seconds\"=>round(Int, time()-started))
                gpu_wait[]"=>"        while host === nothing ? process_running(proc) : !istaskdone(reader)
            sleep(host === nothing ? 1 : 0.2)
            if time()-heartbeat >= 10
                ev = Dict{String,Any}(\"event\"=>\"running\", \"backend\"=>backend, \"alpha_deg\"=>alpha,
                              \"elapsed_seconds\"=>round(Int, time()-started))
                gpu_wait[]",
"        wait(proc)
        AirfoilJobControl.finish!(owned)
        wait(reader)  # Include final buffered lines before reporting completion.
        success(proc) || AirfoilJobControl.check_cancelled()
        success(proc)
        finally
            AirfoilJobControl.finish!(owned)
"=>"        if host !== nothing
            wait(reader)
            point_code[] == 0 && return true
            AirfoilJobControl.check_cancelled()
            return false
        end
        wait(proc)
        AirfoilJobControl.finish!(owned)
        wait(reader)  # Include final buffered lines before reporting completion.
        success(proc) || AirfoilJobControl.check_cancelled()
        success(proc)
        finally
            if host !== nothing          # a process that failed an angle, or was stopped, is not used again
                point_code[] == 0 || close_sweep!(host)
                return point_code[] == 0
            end
            AirfoilJobControl.finish!(owned)
",
"    guarded=get(flow,\"guarded_warm_start\",true)===true && backend in (\"lowspeed\",\"transonic\")
    for (i, alpha) in enumerate(alphas)"=>"    guarded=get(flow,\"guarded_warm_start\",true)===true && backend in (\"lowspeed\",\"transonic\")
    sweep=_lowspeed_sweep(backend,alphas)          # low-speed: one process for all angles
    try
    for (i, alpha) in enumerate(alphas)",
"_lowspeed_point(case,path,flow,alpha,dir,progress,log,warmdir;
                        warm_required=i==1 && initial_warmdir!==nothing)"=>"_lowspeed_point(case,path,flow,alpha,dir,progress,log,warmdir;
                        warm_required=i==1 && initial_warmdir!==nothing,sweep)",
"                                       backend, i, length(alphas), alpha, sprint(showerror, err)))
        end
    end
"=>"                                       backend, i, length(alphas), alpha, sprint(showerror, err)))
        end
    end
    finally
        close_sweep!(sweep)
    end
")
