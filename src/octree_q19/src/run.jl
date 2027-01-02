# Command line, case dispatch and the time loop.
#   julia --project=src/octree_q19 src/octree_q19/main.jl --case <dir> [--build-only] [--resume | --from-case <dir>]
# The case directory holds config.yaml and the STL; outputs go to <dir>/RESULTS as for the existing solver.

"Advance the state by one coarse step: the recursive step over all levels; forces in coarse-lattice units when collected."
function advance!(st::State; collect::Bool=false)
    step_recursive!(st, 1; collect=collect)
    st.step += 1
    collect && reduce_forces!(st)
    st
end

"""
Uniform mass control (the config's `octree_q19.mass_control`, off by default; for closed and periodic cases): the
stored populations and densities of every slot that carries a state, in both buffers, are scaled so that the
mass over the fluid leaves returns to `mass0`. The transfers between levels are cubic in space but not
flux-conserving (READINGS_G2.md, G2.5): a flow crossing the interfaces leaves a one-time gain of order 1e-4; an
inlet/outlet case loses it through the outlet and needs no control.
"""
function mass_control!(st::State{T}) where T
    m = total_mass(st)
    (isfinite(m) && m > 0) || return st
    factor = T(st.mass0 / m)
    for (l, Lv) in enumerate(st.mesh.levels)
        S = st.levels[l]
        @inbounds for o in 1:Lv.nocts, k in 1:8
            kd = Lv.kind[k, o]
            (kd == K_FLUID || kd == K_GHOST || kd == K_COVERED) || continue
            for i in 1:Q
                w = T(WT[i])
                S.f[k, i, o] = (S.f[k, i, o] + w) * factor - w; S.g[k, i, o] = (S.g[k, i, o] + w) * factor - w
            end
            S.rho[k, o] *= factor; S.rhob[k, o] *= factor
        end
    end
    st
end

"""
Whether the loads of one step alone can change sign at every step: a body in cells of level 1 makes one small step per
coarse step, and a part of the lattice's momentum flips from each small step to the next. On finer levels the loads
of an even number of small steps are added up, which takes the flip away.
"""
loads_flip(mesh::OctMesh) = !isempty(mesh.levels[1].cut_slot)

"""
On a mesh whose loads flip, replace the loads just collected by their mean with those of the step before, and keep the
step's own loads for the next one. `st.own_loads` is empty at the first step.
"""
function mean_of_two_steps!(st::State)
    now = (st.forces, st.moment, st.tri_force); own = Array{Float64}[copy(x) for x in now]
    for (x, before) in zip(now, st.own_loads); x .= 0.5 .* (x .+ before); end
    st.own_loads = own
    st
end

"Newtons per unit of coarse-lattice momentum per coarse step: rho_0 dx_1^3 (dx_1 / dt_1) / dt_1."
function force_factor(st::State)
    sc = st.scaling; L = nlevels(st.mesh)
    dx1 = sc.dx_finest * 2.0^(L - 1); dt1 = sc.dt_finest * 2.0^(L - 1)
    st.cfg.flow.density * dx1^3 * sc.velocity_scale / dt1
end
"The last collected force in newtons; symmetry outputs are the mirrored full-model load."
function forces_newton(st::State)
    F = st.forces .* force_factor(st)
    st.cfg.mesh.faces[3] == :symmetry ? [2F[1], 0.0, 2F[3]] : F
end

"""
The mesh of a case: `mesh.oct` beside the config when its hashes match the case, else the sibling mesh
directory's (the app's `native/CASES/mesh` next to `run`), else a fresh build (written beside the config).
"""
function case_mesh(cfg::CaseConfig)
    for candidate in (joinpath(cfg.dir, "mesh.oct"), joinpath(dirname(cfg.dir), "mesh", "mesh.oct"))
        isfile(candidate) || continue
        m = try read_mesh(candidate) catch e; println("[Run] $(candidate): $(sprint(showerror, e)); rebuilding"); nothing end
        m === nothing && continue
        if m.config_sha == cfg.config_sha && m.stl_sha == cfg.stl_sha
            println("[Run] mesh $(candidate) matches the case (config and STL hashes)")
            return m
        end
        println("[Run] mesh $(candidate) belongs to another configuration; rebuilding")
    end
    build_only_case(cfg)
end

"""
Run a case: the time loop over coarse steps from a uniform freestream start, forces every `forces_every` steps, histories,
field planes, surface and volume outputs, periodic checkpoints, and a final summary. `resume` restarts from the
latest checkpoint of RESULTS/checkpoints and refuses when there is none; histories and pictures later than that
checkpoint are written again. Without `resume` a folder that already holds a run is refused. `from_case` starts on a
separately built, finer mesh from another completed case's final checkpoint.
"""
function run_case(cfg::CaseConfig; resume::Bool=false, from_case::Union{Nothing,String}=nothing,
                  expected_checkpoint::Union{Nothing,String}=nothing, expected_checkpoint_bytes::Union{Nothing,Int}=nothing,
                  expected_checkpoint_mtime::Union{Nothing,Float64}=nothing)
    resume && from_case !== nothing && error("Choose either --resume or --from-case, not both")
    identity_count=count(!isnothing,(expected_checkpoint,expected_checkpoint_bytes,expected_checkpoint_mtime))
    identity_count in (0,3) || error("Checkpoint identity requires path, size and modification time together")
    identity_count == 0 || from_case !== nothing || error("Checkpoint identity requires --from-case")
    expected_checkpoint_bytes === nothing || expected_checkpoint_bytes >= 0 || error("Checkpoint size must be nonnegative")
    expected_checkpoint_mtime === nothing || isfinite(expected_checkpoint_mtime) || error("Checkpoint modification time must be finite")
    t_start = time()
    POSITIVITY_LIMITED_CELLS[] = 0
    out = joinpath(cfg.dir, "RESULTS")
    if from_case !== nothing
        isdir(from_case) || error("Refinement source directory does not exist")
        realpath(from_case) != realpath(cfg.dir) || error("Refinement source and target must be different case directories")
        (isdir(joinpath(out,"csv")) || isdir(joinpath(out,"checkpoints"))) && error("Refinement target already contains run data; choose a new target case")
    end
    from = latest_checkpoint(out); history = joinpath(out, "csv", "forces.csv")
    resume && from === nothing && error("--resume: there is no checkpoint in $(joinpath(out, "checkpoints")); start the case without --resume in a folder without results")
    resume || (from === nothing && (!isfile(history) || countlines(history) <= 1)) ||
        error("$out already holds a run; continue it with --resume, or start in a new case folder (its checkpoints and pictures would be mixed with the new ones)")
    if resume          # before anything in the folder is changed
        step = open(io -> checkpoint_head(io, cfg.precision, cfg.config_sha, cfg.stl_sha), from.path)
        step == from.step || error("the checkpoint $(from.path) holds step $step, not the step of its name")
    end
    mkpath(out)
    println("[Run] $(SOLVER_NAME): $(cfg.name), $(cfg.outputs.steps) coarse steps, precision $(cfg.precision), threads $(Threads.nthreads())")
    # A refinement restart must never trigger case_mesh's automatic rebuild,
    # which could overwrite a user-supplied mesh before validation.
    mesh = from_case === nothing ? case_mesh(cfg) : first(refinement_source_mesh(cfg; role="target"))
    sc = lattice_scaling(cfg)
    L = nlevels(mesh)
    W = sum(p["fluid"] * 2^(p["level"] - 1) for p in mesh.counts["per_level"])
    println(@sprintf("[Run] %d levels, %d fluid cells, work %.4g cell updates per coarse step; dt_finest %.4g s, u_lattice %.3f, tau %s, Re %.4g",
            L, mesh.counts["fluid_total"], W, sc.dt_finest, sc.u_lattice, string(round.(sc.tau; digits=6)), sc.reynolds))
    println("[Run] outer faces: ", join(("$n $f" for (n, f) in zip(("inlet side", "outlet side", "y_min", "y_max", "z_min", "z_max"), cfg.mesh.faces)), ", "))
    flush(stdout)
    if from_case === nothing
        st = State(mesh, cfg, cfg.precision)
        initialise_uniform!(st, 1.0, sc.u_lattice, 0.0, 0.0)
    else
        println("[Refinement] Loading the completed source stage and transferring its state; this startup is not exactly conservative.");flush(stdout)
        st,transfer_report = refinement_start(cfg,mesh,from_case;
            expected_checkpoint,expected_bytes=expected_checkpoint_bytes,expected_mtime=expected_checkpoint_mtime)
        receipt=joinpath(out,"refinement_start.toml")
        open(receipt*".tmp","w") do io; TOML.print(io,transfer_report); end
        mv(receipt*".tmp",receipt;force=true)
        println(@sprintf("[Refinement] Restored coarse step %d, %.6g s; %d visible fallback cells, max %.6g m; receipt %s",
            st.step,transfer_report["source_physical_time_s"],transfer_report["visible_fallback_cells"],transfer_report["maximum_fallback_distance_m"],receipt));flush(stdout)
    end
    resume && read_checkpoint!(st, from.path, nothing)          # the whole of it before anything is changed: one that ends too early leaves the folder as it was
    resume && cut_histories!(out, from.step)
    h = open_histories(out; append=resume)
    resume && println("[Run] resumed at step $(resume_checkpoint!(st, out, h))")
    from_case === nothing || (h.mean_from = transfer_report["source_physical_time_s"])
    println(@sprintf("[Run] the means of the loads start %.4g chord flow times %s; loads are totals, pressure and friction are not told apart (columns _p carry the total)", cfg.outputs.averaging_start_ctu, h.mean_from > 0 ? "after the hand-over from the coarser run" : "into the run"))
    sampler = field_sampler(st)
    wm0 = wall_model_summary(st)
    wm0 === nothing || println(@sprintf("[Walls] wall function on (Reichardt%s, sampling %s, filter %d steps): level %d has %d cut cells, %d with a model (%d sample away from the wall cell)",
            cfg.walls.pressure_gradient ? " with the adverse-pressure-gradient term" : "", cfg.walls.sampling, cfg.walls.filter_steps, wm0.level, wm0.cut_cells, wm0.model_cells, wm0.sampled_away))
    steps = cfg.outputs.steps; o = cfg.outputs
    tri_factor = force_factor(st)
    F = zeros(3); M = zeros(3); coeffs = copy(h.last)        # of a resumed run: the loads of its checkpoint
    t_last = time(); step_last = st.step; last_ckpt = time()
    write_provenance(out, cfg, mesh.counts["reports"] isa AbstractDict ? get(mesh.counts, "mesh_sha", "") : "")
    if o.startup_slices && !resume && st.step==0
        println("[InitialFields] Writing step 0 initialized flow planes; these are initialization data, not converged results.")
        export_planes(mesh,cfg,sc,0,joinpath(out,"SLICES");with_fields=true,sampler=sampler)
        flush(stdout)
    end
    recorded(step) = step==1 || step % o.forces_every == 0 || step == steps
    pictured(step) = step % o.slice_every == 0 || step == steps
    loaded(step) = recorded(step) || (pictured(step) && (o.surface_lbmp || o.surface_vtk))        # the surface pictures need the loads of their own step
    flips = loads_flip(mesh)
    flips && println("[Run] the body stands in the coarsest cells: the loads of a step are the mean of that step and the one before it")
    while st.step < steps
        step = st.step + 1
        record = recorded(step); picture = pictured(step)
        collect = loaded(step) || flips          # every step where the loads flip: the next row needs them, also after a stop at any step
        advance!(st; collect=collect)
        flips && mean_of_two_steps!(st)
        rmin, rmax, umax = state_extrema(st)
        (isfinite(rmin) && isfinite(rmax) && isfinite(umax) && rmin > 0.2 && umax < 0.5) ||
            error("the state is leaving the stable range at step $step (rho_min $rmin, rho_max $rmax, |u|max $umax); stopping")
        if record
            F .= forces_newton(st); M .= moments_newton(st)
            coeffs .= coefficients(st, F, M)
            write_forces!(h, st, F, M, coeffs; sample=step == 1 || step % o.forces_every == 0)
        end
        cfg.mass_control && step % o.diagnostics_every == 0 && mass_control!(st)
        if step==1 || step % o.diagnostics_every == 0 || step == steps
            now = time(); dt = now - t_last; n = step - step_last
            mlups = n * W / max(dt, 1e-9) / 1e6; ips = n / max(dt, 1e-9)
            write_convergence!(h, st, (coeffs[1], coeffs[2], coeffs[3]), mlups, ips)
            println(@sprintf("[Step] DONE step %d of %d: %.2f MLUPS, %.3f steps/s, rho %.4f..%.4f, |u|max %.4f, Cd %.4f Cl %.4f Cs %.4f, elapsed %.0f s, positivity_limited %d",
                    step, steps, mlups, ips, rmin, rmax, umax, coeffs[1], coeffs[2], coeffs[3], now - h.t_wall0, POSITIVITY_LIMITED_CELLS[]))
            flush(stdout)
            t_last = now; step_last = step
        end
        if picture
            export_planes(mesh, cfg, sc, step, joinpath(out, "SLICES"); with_fields=true, sampler=sampler)
            (o.surface_lbmp || o.surface_vtk) && write_surface!(st, out, step, st.tri_force .* tri_factor)
            # Pressure sampling is independent of force collection and never inherits a facet average.
            if o.wall_samples && (o.surface_lbmp || o.surface_vtk)
                wall_frame=write_wall_surface!(st, out, step; replace=resume)
                o.surface_vtk && write_wall_surface_vtp(wall_frame; replace=resume)
            end
        end
        if (o.volume_vtk && step % o.output_every == 0) || (o.volume_vtk && step == steps)
            write_volume!(st, out, step)
        end
        if o.checkpoint_minutes > 0 && (time() - last_ckpt) / 60 >= o.checkpoint_minutes
            write_checkpoint!(st, out, h; keep=o.checkpoint_keep); last_ckpt = time()
            println("[Checkpoint] step $step written"); flush(stdout)
        end
    end
    o.checkpoint_minutes > 0 && write_checkpoint!(st, out, h; keep=o.checkpoint_keep)
    close_histories(h)
    summary = Dict{String,Any}("case" => cfg.name, "solver" => SOLVER_NAME, "status" => "completed_steps", "steps" => st.step,
        "convergence_assessed"=>false,"converged"=>false,"force_split_available"=>false,
        "force_note"=>"Full-model totals; symmetry mirrored. Pressure/viscous force decomposition is unavailable; legacy _p/_v columns must not be interpreted as a physical split.",
        "wall_seconds" => time() - t_start, "levels" => L, "fluid_cells" => mesh.counts["fluid_total"], "work_per_step" => W,
        "Cd" => coeffs[1], "Cl" => coeffs[2], "Cs" => coeffs[3], "averaging_start_ctu" => o.averaging_start_ctu, "averaging_counted_from_s" => h.mean_from, "mean_samples" => h.n_avg,
        "written_utc" => Dates.format(Dates.now(Dates.UTC), "yyyy-mm-ddTHH:MM:SS") * "Z")
    if h.n_avg > 0
        summary["Cd_mean"] = h.sums[1] / h.n_avg; summary["Cl_mean"] = h.sums[2] / h.n_avg
    else
        summary["mean_note"] = "No mean loads: the run ended before its averages start (averaging_start_ctu)."
    end
    wm1 = wall_model_summary(st)
    if wm1 !== nothing
        summary["wall_function"] = Dict{String,Any}("law" => "reichardt", "pressure_gradient" => cfg.walls.pressure_gradient, "sampling" => String(cfg.walls.sampling), "filter_steps" => cfg.walls.filter_steps,
            "level" => wm1.level, "cut_cells" => wm1.cut_cells, "model_cells" => wm1.model_cells, "friction_cells" => wm1.friction_cells,
            "yplus_q10" => wm1.yplus_q10, "yplus_median" => wm1.yplus_median, "yplus_q90" => wm1.yplus_q90)
        println(@sprintf("[Walls] finest wall cells at the end: y+ %.0f / %.0f / %.0f (10 %%, median, 90 %%) over %d cells with friction; %d without (at rest or separated)", wm1.yplus_q10, wm1.yplus_median, wm1.yplus_q90, wm1.friction_cells, wm1.model_cells - wm1.friction_cells))
    end
    open(joinpath(out, "octree_run_summary.toml"), "w") do io; TOML.print(io, summary) end
    println(@sprintf("[Run] completed %d steps in %.0f s", st.step, time() - t_start)); flush(stdout)
    st
end

function main(args::Vector{String})
    case = ""; build_only = nothing; resume = false; from_case = nothing
    expected_checkpoint=nothing;expected_checkpoint_bytes=nothing;expected_checkpoint_mtime=nothing
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--case"
            i += 1; i <= length(args) || error("--case needs a directory"); case = args[i]
        elseif a == "--build-only"
            build_only = true
        elseif a == "--resume"
            resume = true
        elseif a == "--from-case"
            i += 1; i <= length(args) || error("--from-case needs a completed source run directory"); from_case = args[i]
        elseif a == "--from-checkpoint"
            i += 1; i <= length(args) || error("--from-checkpoint needs a path"); expected_checkpoint = args[i]
        elseif a == "--source-checkpoint-bytes"
            i += 1; i <= length(args) || error("--source-checkpoint-bytes needs a value"); expected_checkpoint_bytes = parse(Int,args[i])
        elseif a == "--source-checkpoint-mtime"
            i += 1; i <= length(args) || error("--source-checkpoint-mtime needs a value"); expected_checkpoint_mtime = parse(Float64,args[i])
        elseif a == "--help" || a == "-h"
            println("usage: main.jl --case <dir> [--build-only] [--resume | --from-case <completed-source-dir>]"); return 0
        else
            error("unknown argument $a")
        end
        i += 1
    end
    isempty(case) && error("--case <dir> is required")
    isdir(case) || error("no such case directory: $case")
    cfg = load_case(case; build_only=build_only)
    if cfg.build_only
        from_case === nothing || error("--from-case cannot be used with --build-only")
        build_only_case(cfg)
        return 0
    end
    run_case(cfg; resume=resume, from_case, expected_checkpoint, expected_checkpoint_bytes, expected_checkpoint_mtime)
    0
end
