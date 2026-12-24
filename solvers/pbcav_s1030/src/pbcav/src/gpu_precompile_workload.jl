# Two tiny steady cases on the GPU (a sharp trailing edge; a blunt one with a Gurney flap) with the settings Airfoil Lab sends. They run while the
# GPU variant of the package is compiled (PBCavNativeCache.jl), so that a job finds its GPU code ready. The results are thrown away. A kernel or a
# setting they do not reach is compiled by the job that needs it, as before.
_capture(f) = CUDA.capture(f)
"The solver's hook for recorded launches (mesh_faces.jl, PB_GRAPH), made here so that it is compiled with the package."
attach_graphs!() = PBCav.pb_graph_backend!(_capture, CUDA.instantiate, CUDA.launch)

const GPU_COMMON = Dict("PB_DOMAIN"=>"freeair", "PB_STOP"=>"run", "PB_TURBULENCE"=>"sst", "PB_SST_TU_INF"=>"0.01", "PB_SST_MUT_RATIO"=>"10", "PB_DT"=>"0.25", "PB_RE"=>"3e6",
    "PB_ALPHA"=>"4", "PB_STEADY_TOL"=>"1e-6", "PB_TURB_STEADY_TOL"=>"1e-7", "PB_N_OUTER_MAX"=>"40", "PB_VORTEX"=>"point", "PB_VORTEX_EVERY"=>"10", "PB_VORTEX_RELAX"=>"0.5",
    "PB_START"=>"kutta", "PB_MARCH"=>"steady", "PB_BACKEND"=>"cuda", "PB_SPEED"=>"auto", "PB_CPU_LAUNCH"=>"fixed", "PB_LINE_SOLVER"=>"pcr_split", "PB_CPL_AU"=>"0.95", "PB_CPL_RESTART"=>"60", "PB_CPL_MAXIT"=>"300",
    "PB_CPL_VISC_NONORTH"=>"jacobian", "PB_TURB_OMEGA_BOUND"=>"0.2", "PB_TURB_STEP_RELAX"=>"0.5")
const GPU_SHARP = Dict("PB_MESH"=>"128,64,2e-5,1.30,40,32", "PB_MESH_LE_DS"=>"1e-3", "PB_MESH_TE_BASE"=>"0")
const GPU_FLAP = Dict("PB_MESH"=>"128,64,1e-4,1.20,40,32", "PB_MESH_LE_DS"=>"0", "PB_MESH_TE_BASE"=>"16", "PB_MESH_TE_DS"=>"3.2e-4", "PB_MESH_TE_TOPOLOGY"=>"strip",
    "PB_MESH_REMAP"=>"common", "PB_MESH_REMAP_STRIP"=>"graded", "PB_TURB_MUT_BASE"=>"committed", "PB_BAFFLE"=>"gurney:side=lower,h=0.02")

"NACA 0012, its base opened to `base` chords."
function _gpu_section(path, base)
    x = [0.5*(1 - cospi(i/200)) for i in 0:200]; t0 = 0.2969 - 0.1260 - 0.3516 + 0.2843 - 0.1036
    y(x) = 0.6*(0.2969*sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4 - t0*x) + base/2*x
    open(path, "w") do io
        println(io, "NACA 0012"); foreach(x -> println(io, x, " ", y(x)), reverse(x)); foreach(x -> println(io, x, " ", -y(x)), x[2:end])
    end
    path
end

"The parallel line solver is compiled for each power of two of the longest line, and for each cut of longer lines: all of them, on one line of eight cells."
function _gpu_line_sizes(be)
    d(x) = PBCav._dev(be, x); n = 8; v(a) = d(fill(a, n)); NM = 32; line = (d(Int32[1]), d(Int32[1, n + 1]), d(Int32.(1:n)), v(0.0), v(1.0), v(0.0), Int32(0))
    while (q = PBCav.pcr_shape(NM)) !== nothing
        PBCav._launch_wg!(PBCav._k_line_pcr!, be, q[2], q[2], v(0.0), v(0.0), v(1.0), line..., Val(q[1]), Val(q[3]), Val(q[4])); NM *= 2
    end
    for len in (1024, 2048, 4096)
        q = PBCav.pcr_split_shape(len); PBCav._launch_wg!(PBCav._k_line_pcr_split!, be, q[2] << q[5], q[2], v(0.0), v(0.0), v(1.0), line..., Val(q[1]), Val(q[3]), Val(q[4]), Val(q[5]))
    end
end

"One tiny case through the calls of Airfoil Lab's workers on the backend `be`; `steps` pseudo-steps on the coarsened mesh and on the mesh."
function _gpu_case(be, own, foil, dir; steps)
    k, src = PBCav.read_knobs(merge(GPU_COMMON, own, Dict("PB_FOIL"=>foil, "PB_BACKEND"=>be isa CUDABackend ? "cuda" : "cpu"))); PBCav.apply_speed_auto!(k, src); PBCav.pb_cpu_launch!(k["PB_CPU_LAUNCH"])
    b = PBCav.cblocks(PBCav.generate_v1(PBCav.mesh_call(k, src)); label="tiny"); q = PBCav.remap_spec(k); q === nothing || (b = PBCav.remap_columns(b, q).blocks)
    b = PBCav.freeair_blocks(b); plan = nothing; haskey(own, "PB_BAFFLE") && ((b, plan) = PBCav.apply_baffle(b, k))
    mc = plan === nothing ? PBCav.build_faces(b; backend=PBCav.CPU()) : PBCav.build_faces(b; backend=PBCav.CPU(), baffle=plan); m = PBCav.to_backend(be, mc)
    fs = PBCav.FreeStream(; alpha=k["PB_ALPHA"]); bc = PBCav.freeair_bcset(m, fs; backend=be); cfg = PBCav.freeair_config(k; backend=be); st = PBCav.allocate_state(m; backend=be); w = PBCav.pbwork(m, bc, cfg)
    G = plan === nothing ? PBCav.kutta_circulation(m, bc, cfg, fs; work=w)[1] : PBCav.lifting_circulation(m, bc, cfg, fs; work=w)
    PBCav.vortex_projection_start!(st, m, bc, cfg, fs, G; work=w); pv = PBCav.PointVortex(; relax=k["PB_VORTEX_RELAX"], every=k["PB_VORTEX_EVERY"], G)
    tol = (steady_tol=k["PB_STEADY_TOL"], turb_steady_tol=k["PB_TURB_STEADY_TOL"]); control = Dict{String,Any}(); stop(s) = false; step(s, r, led) = nothing
    PBCav.steady_coarse_start!(st, m, b, bc, cfg, fs, pv; baffle=plan, work=w, wall_cap=600.0, max_steps=steps, min_cells=100, on_step=step, stop_requested=stop, tol...)
    r = open(io -> PBCav.freeair_steady!(st, m, bc, cfg, fs; wall_cap=600.0, vortex=pv, max_steps=steps, history=io, work=w, on_step=step, control, stop_requested=stop, tol...), joinpath(dir, "history.csv"), "w")
    # the accelerated steps and the full turbulence derivatives, which a normal case reaches once its turbulence has formed
    o = PBCav.SteadyOptions(; anderson_start=1e30, turb_formed=1e30)
    PBCav.freeair_steady!(st, m, bc, cfg, fs; opt=o, wall_cap=600.0, vortex=pv, max_steps=steps, work=w, on_step=step, stop_requested=stop, tol...)
    _gpu_line_sizes(be); T = w.turb                                         # and the accelerated sweeps, which only large meshes need
    PBCav._kw_accelerated!(T.k, T.ksys, m, T, T.kin, cfg, x -> PBCav.line_gs_sweep!(x, T.ksys, m, T.fjk, T.rw, T.zw, cfg.line_solver; backend=be), 0.0, 3)
    PBCav.loads_gradients!(PBCav.LoadsWork(m; backend=be), st, m, bc, w, cfg); PBCav.surface_distribution(r.lw, m, fs); PBCav.wall_shear(st, m, bc, cfg; L=2, form=:assembled, work=w)
    PBCav.floor_census(st, m, cfg); PBCav.omega_bound_census!(w, m, st, bc, cfg); PBCav.pb_maxabs(PBCav.lev(st.mut, 2); backend=be)
    PBCav.write_freeair_checkpoint(joinpath(dir, "state.pbrestart"), m, st, bc, k; control, ledger=r.ledger, vortex=pv); PBCav.write_freeair_vtu(joinpath(dir, "fields.vtu"), m, st, cfg, fs)
    foreach(f -> Array(getfield(st, f)), PBCav.STATE_FIELDS)
    r.nstep
end

"The two cases. The package is stored as this leaves it, so the module's run switches get their values back."
function _gpu_sst_workload(be=CUDABackend())
    gpu = be isa CUDABackend; steps = gpu ? 14 : 3
    switches = (PBCav.PB_DOT, PBCav.PB_CPU_LAUNCH, PBCav.PB_SYNC, PBCav.PB_GRAPH); found = map(getindex, switches)
    gpu && PBCav.gpu_gate("compiling the solver for the GPU")          # one owner of the GPU at a time; the caller holds the lock
    attach_graphs!()
    try
        mktempdir() do dir
            redirect_stdout(devnull) do
                _gpu_case(be, GPU_SHARP, _gpu_section(joinpath(dir, "sharp.dat"), 0.0), mkdir(joinpath(dir, "sharp")); steps) +
                    _gpu_case(be, GPU_FLAP, _gpu_section(joinpath(dir, "blunt.dat"), 0.01), mkdir(joinpath(dir, "flap")); steps)
            end
        end
    finally
        foreach(setindex!, switches, found)
    end
end
