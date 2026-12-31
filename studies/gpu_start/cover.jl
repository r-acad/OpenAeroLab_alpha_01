# Cover what the tiny cases do not reach by themselves: the accelerated steps, the frozen strain limiter, and the line solver's sizes.   cover.jl <gpu_precompile_workload.jl>
f=ARGS[1];s=read(f,String);rep(a,b)=(count(a,s)==1 || error("not once: ",first(a,60));global s=replace(s,a=>b))
rep("""    PBCav.loads_gradients!(""","""    # the accelerated steps and the full turbulence derivatives, which a normal case reaches once its turbulence has formed
    o = PBCav.SteadyOptions(; anderson_start=1e30, turb_formed=1e30)
    PBCav.freeair_steady!(st, m, bc, cfg, fs; opt=o, wall_cap=600.0, vortex=pv, max_steps=steps, work=w, on_step=step, stop_requested=stop, tol...)
    _gpu_line_sizes(be)
    PBCav.loads_gradients!(""")
rep("""\"One tiny case through""","""\"The parallel line solver is compiled for each power of two of the longest line: all of them, on one line of eight cells.\"
function _gpu_line_sizes(be)
    d(x) = PBCav.to_backend(be, x); n = 8; v(a) = d(fill(a, n)); NM = 32
    while (q = PBCav.pcr_shape(NM)) !== nothing
        PBCav._launch_wg!(PBCav._k_line_pcr!, be, q[2], q[2], v(0.0), v(0.0), v(1.0), d(Int32[1]), d(Int32[1, n + 1]), d(Int32.(1:n)), v(0.0), v(1.0), v(0.0), Int32(0),
                          Val(q[1]), Val(q[3]), Val(q[4])); NM *= 2
    end
end

\"One tiny case through""")
write(f,s)
