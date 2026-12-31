include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
rep(joinpath(ARGS[1],"apps","airfoil_web","src","backends","cfd_backend.jl"),
"            if host !== nothing          # a process that failed an angle, or was stopped, is not used again
                point_code[] == 0 || close_sweep!(host)
                return point_code[] == 0
            end
            AirfoilJobControl.finish!(owned)
            wait(proc)
            reader === nothing || (try wait(reader) catch end)
            backend == \"lowspeed\" && AirfoilGPULock.release_if_pid!(wpid) &&
                _deliver_log(log, \"Released the GPU lock that worker pid \$(wpid) left behind.\")
"=>"            if host !== nothing          # a process that failed an angle, or was stopped, is not used again
                point_code[] == 0 || close_sweep!(host)
            else
                AirfoilJobControl.finish!(owned)
                wait(proc)
                reader === nothing || (try wait(reader) catch end)
                backend == \"lowspeed\" && AirfoilGPULock.release_if_pid!(wpid) &&
                    _deliver_log(log, \"Released the GPU lock that worker pid \$(wpid) left behind.\")
            end
")
