# Runs the repository's tests, each in its own Julia process, and says at the end which passed.
#   julia --startup-file=no tools/tests/run_all.jl [--jobs=2] [--logs=folder] [--install] [--list] [group or test ...]
# Without a name: every test that this computer can run. --install: only installs the packages that the named tests need. --list: only names them.
# GitHub runs the same command on every change, a job for each group (.github/workflows/tests.yml); `gpu` needs an NVIDIA card and is not run there.
# A test passes when its process ends with 0, its log holds a test table, and no check in it failed or broke off.
# A new file in tools/tests must be listed here, or the runner refuses to start.
using Dates, Printf

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const APP, SOLVERS, LOWSPEED, LATTICE = "third_party/JXfoil", "src", "solvers/pbcav_s1030/src/pbcav", "src/octree_q19"      # the package set that a test uses

struct Item; name::String; group::String; project::String; threads::Int; minutes::Int; end      # minutes: it is stopped after so many
list(group, project, names...; threads=2, minutes=40) = [Item(n, group, project, threads, minutes) for n in names]
const TESTS = vcat(
    list("app", APP, "aero_lab_markup", "aero_large_file_copy", "aero_output_storage", "aero_q19_refinement", "aero_q19_stage_reference", "aero_symmetry_placement", "aero_view_capture",
        "aero_wall_surface", "airfoil_bspline", "airfoil_control_surface", "airfoil_dat_import", "airfoil_experimental_admission", "airfoil_mass_diagnostics", "airfoil_newton_method", "airfoil_nurbs",
        "airfoil_result_locations", "airfoil_workflow_component", "browser_handoff", "job_cancellation", "job_progress", "pbcav_snapshot_guard", "q19_memory_admission", "q19_octree_app", "q19_output_cadence",
        "section_design", "section_evidence", "solver_fidelity", "telegram_client", "timed_snapshots", "validation_cases", "wall_sample_plot", "web_markup"),
    list("panel", APP, "panel_method"; minutes=90),
    list("lowspeed", APP, "lowspeed_auto_geometry", "lowspeed_initial_flow", "lowspeed_native_cache", "lowspeed_steady_mode", "lowspeed_sweep", "lowspeed_transition", "pbcav_wall_nodes"; minutes=60),
    list("lowspeed", LOWSPEED, "pbcav_airfoil_geometry", "pbcav_coupled_fgmres", "pbcav_elements", "pbcav_farfield_outflow", "pbcav_hinge", "pbcav_known_solutions", "pbcav_line_split", "pbcav_mesh_refine", "pbcav_native_outputs",
        "pbcav_rans_controls", "pbcav_sensitivity", "pbcav_separation", "pbcav_spalart", "pbcav_sst_inner"; threads=4, minutes=90),
    list("march", LOWSPEED, "pbcav_steady_march"; threads=4, minutes=150),
    list("transition", LOWSPEED, "pbcav_transition"; threads=4, minutes=240),
    list("transonic", SOLVERS, "ch_transonic_features", "cmesh_geometric_muscl", "cmesh_kinetic_entropy_floor", "cmesh_kinetic_flux_variants", "cmesh_marched_mesh", "cmesh_metrics_precision", "cmesh_newton_cfl_adapt",
        "cmesh_newton_res_tol", "cmesh_newton_sa", "cmesh_newton_unsteady", "cmesh_newton_unsteady_pair", "cmesh_sa_comp", "cmesh_shear_floor_levels", "cmesh_species_ch_freestream", "cmesh_sst_a1", "cmesh_sst_limiter_band",
        "cmesh_sst_raw_equations", "cmesh_sst_separation", "cmesh_steady_blocks", "cmesh_steady_newton", "cmesh_steady_newton_pair", "cmesh_thermal_precision", "cmesh_turb_advection", "rans_acceleration", "rans_checkpoint",
        "sst_metric_defaults", "thermal_fv", "transonic_fixed_mesh_bc"; threads=4, minutes=60),
    list("lattice", LATTICE, "q19_cavity_sealing", "q19_config_hash", "q19_kernel", "q19_loads", "q19_octree_generator", "q19_octree_geometry", "q19_octree_lattice", "q19_octree_levels", "q19_octree_poiseuille", "q19_octree_step",
        "q19_octree_symmetry", "q19_octree_uniform_init", "q19_outer_faces", "q19_parallel_extrema", "q19_positivity", "q19_refinement_start", "q19_resume", "q19_settings", "q19_wall_model", "q19_wall_surface", "q19_wall_vtp"; threads=4, minutes=60),
    list("solvers", SOLVERS, "hydrofoil_solver", "shared_curves", "shared_fast_lu", "shared_vector_dual", "transonic_design"; threads=4, minutes=90),
    list("solvers", LOWSPEED, "low_speed_stability", "turbulence_box"; threads=4, minutes=90),
    list("install", APP, "gr_windows_runtime", "install_packages", "windows_installer", "windows_launcher", "windows_setup_scratch", "windows_vcredist"),
    list("gpu", APP, "lowspeed_gpu_code"))
const HELPERS = ("run_all", "aero_case_file_keys", "q19_octree_geometry_helpers")                                          # read by tests, none themselves
const GROUPS = unique(t.group for t in TESTS)
# package sets that a group's tests reach beside their own: the app loads the lattice solver and starts the others as programs of their own
const BESIDE = Dict("app" => [LATTICE, LOWSPEED, SOLVERS], "lowspeed" => [LOWSPEED], "lattice" => [SOLVERS], "solvers" => [LATTICE])
packages(tests) = unique(vcat([t.project for t in tests], (get(BESIDE, g, String[]) for g in unique(t.group for t in tests))...))

"What the tables of a log say: (checks in all, those that failed or broke off, those skipped or known to fail, tables). A column's number ends below its title."
function tally(lines)
    all = bad = skipped = tables = 0
    for (i, line) in enumerate(lines)
        startswith(line, "Test Summary:") && i < length(lines) || continue; tables += 1; row = lines[i+1]
        number(title) = (r = findfirst(Regex("\\b$title\\b"), line); r === nothing && return 0; e = min(last(r), lastindex(row)); e < last(r) && return 0; m = match(r"(\d+)$", SubString(row, 1, e)); m === nothing ? 0 : parse(Int, m[1]))
        all += number("Total"); bad += number("Fail") + number("Error"); skipped += number("Broken")
    end
    all, bad, skipped, tables
end

function run_test(t::Item, logs)
    log = joinpath(logs, "$(t.name).log"); start = time()
    cmd = addenv(setenv(`$(Base.julia_cmd()[1]) --startup-file=no --threads=$(min(t.threads, Sys.CPU_THREADS)) --project=$(joinpath(ROOT, t.project)) $(joinpath(@__DIR__, t.name * ".jl"))`; dir=ROOT), "OPENBLAS_NUM_THREADS" => "1")
    job = open(io -> run(pipeline(ignorestatus(cmd); stdin=devnull, stdout=io, stderr=io); wait=false), log, "w"); late = false
    while process_running(job); time() - start > 60t.minutes && (late = true; kill(job); break); sleep(0.5); end; wait(job)
    lines = [replace(l, r"\e\[[0-9;]*m" => "") for l in eachline(log)]; all, bad, skipped, tables = tally(lines)
    why = late ? "stopped after $(t.minutes) minutes" : bad > 0 || any(contains(r"^(.*: )?(Test Failed|Error During Test) at "), lines) ? "$bad of $all checks failed" : job.exitcode != 0 || job.termsignal != 0 ? "ended with $(job.exitcode)" : tables == 0 || all == 0 ? "no check ran" : ""
    (; t, why, all, skipped, seconds=round(Int, time() - start), lines)
end

"The part of a log that shows what went wrong: from the first failed check on, else from the first error, else its end."
function excerpt(lines; n=14)
    i = something(findfirst(contains(r"Test Failed at|Error During Test at"), lines), findfirst(startswith("ERROR"), lines), max(1, length(lines) - n + 1))
    [first(l, 300) for l in lines[i:min(end, i + n - 1)]]
end

function main(args)
    here = Set(first(splitext(f)) for f in readdir(@__DIR__) if endswith(f, ".jl")); known = union(Set(t.name for t in TESTS), HELPERS)
    here == known || error("tools/tests/run_all.jl does not list the tests that are there: ", join(sort!(collect(symdiff(here, known))), ", ")); allunique(t.name for t in TESTS) || error("a test is listed twice")
    option(name, default) = (i = findlast(startswith("--$name="), args); i === nothing ? default : String(split(args[i], '='; limit=2)[2])); names = filter(!startswith("--"), args)
    for a in args; startswith(a, "--") && !(a in ("--list", "--install") || startswith(a, "--jobs=") || startswith(a, "--logs=")) && error("unknown option $a"); end
    for q in names; q in GROUPS || any(t -> t.name == q, TESTS) || error("no group or test $q; groups: ", join(GROUPS, ", ")); end
    chosen = filter(t -> isempty(names) ? t.group != "gpu" && (Sys.iswindows() || t.group != "install") : t.group in names || t.name in names, TESTS)
    "--list" in args && (foreach(t -> println(rpad(t.group, 12), t.name), chosen); return 0)
    if "--install" in args
        for p in packages(chosen); println("packages of ", p); flush(stdout); run(setenv(`$(Base.julia_cmd()[1]) --startup-file=no --project=$(joinpath(ROOT, p)) -e "using Pkg; Pkg.instantiate(); Pkg.precompile()"`; dir=ROOT)); end; return 0
    end
    logs = mkpath(abspath(option("logs", mktempdir(; prefix="tests_", cleanup=false)))); jobs = parse(Int, option("jobs", "1")); println(length(chosen), " tests, logs in ", logs); flush(stdout)
    done = asyncmap(t -> (q = run_test(t, logs); @printf("%s  %-32s %5d s  %5d checks%s%s\n", isempty(q.why) ? "pass" : "FAIL", t.name, q.seconds, q.all, q.skipped > 0 ? ", $(q.skipped) skipped" : "", isempty(q.why) ? "" : ": " * q.why); flush(stdout); q), chosen; ntasks=jobs)
    failed = filter(q -> !isempty(q.why), done)
    for q in failed
        println("\n--- ", q.t.name, ": ", q.why); foreach(println, excerpt(q.lines))
        get(ENV, "GITHUB_ACTIONS", "") == "true" && println("::error title=", q.t.name, ": ", q.why, "::", replace(join(excerpt(q.lines), "\n"), "%" => "%25", "\r" => "", "\n" => "%0A"))
    end
    page = get(ENV, "GITHUB_STEP_SUMMARY", ""); isempty(page) || open(page, "a") do io
        println(io, "| Test | Result | Checks | Skipped | Time |\n|---|---|---:|---:|---:|"); for q in done; println(io, "| ", q.t.name, " | ", isempty(q.why) ? "passed" : "**" * q.why * "**", " | ", q.all, " | ", q.skipped, " | ", q.seconds, " s |"); end
    end
    println("\n", length(done) - length(failed), " of ", length(done), " tests passed, ", sum(q -> q.all, done; init=0), " checks, ", sum(q -> q.skipped, done; init=0), " skipped", isempty(failed) ? "" : "; failed: " * join((q.t.name for q in failed), ", "))
    isempty(failed) ? 0 : 1
end
abspath(PROGRAM_FILE) == @__FILE__() && exit(main(ARGS))
