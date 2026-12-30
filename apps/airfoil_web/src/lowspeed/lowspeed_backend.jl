# App orchestration of the "lowspeed" backend: version 2's pressure-based incompressible solver (PBCav) in free air.
# Included inside CFDBackend. The HTTP process loads no PBCav code: each point runs lowspeed_worker.jl in a separate
# Julia process from a manifest-verified vendored PBCav snapshot, or a historical worktree.
# The vendored solver (solvers/pbcav_s1030) is based on a43013d1 with the local changes recorded in its manifest.

isdefined(@__MODULE__, :RANSConvergence) ||
    include(joinpath(@__DIR__, "..", "backends", "rans_convergence.jl"))
include(joinpath(@__DIR__, "lowspeed_transition.jl"))

"The vendored PBCav snapshot, its upstream base commit and its manifest (it has separately recorded local changes).
AIRFOIL_LOWSPEED_SNAPSHOT overrides the path of the snapshot for a test (no manifest check); the commit is then read from that worktree
and recorded."
const LOWSPEED_VENDOR_SNAPSHOT = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "solvers", "pbcav_s1030"))
const LOWSPEED_PIN = (snapshot=LOWSPEED_VENDOR_SNAPSHOT, commit="a43013d1", manifest="lowspeed_snapshot_manifest_s1030.toml")
lowspeed_pin() = LOWSPEED_PIN
const LOWSPEED_SNAPSHOT_DEFAULT = LOWSPEED_PIN.snapshot
const LOWSPEED_COMMIT_PINNED = LOWSPEED_PIN.commit
"""The merged head's W6b settings and the measured CPU launch mode, named explicitly in every low-speed point.
PB_CPL_AU and PB_CPL_RESTART are the time march's (HL2, 23 Dec 2026: 1,674 s against 2,424 s with 0.8 and 30, the same loads); the steady
mode names its own (LOWSPEED_STEADY_KNOBS).
The GPU override keeps its registered fixed launch mode."""
const LOWSPEED_W6B_KNOBS = ("PB_CPL_AU"=>"0.99", "PB_CPL_RESTART"=>"120", "PB_CPL_MAXIT"=>"300", "PB_CPL_VISC_NONORTH"=>"jacobian", "PB_TURB_OMEGA_BOUND"=>"0.2", "PB_CPU_LAUNCH"=>"balanced", "PB_TURB_STEP_RELAX"=>"0.5")
lowspeed_snapshot() = normpath(get(ENV, "AIRFOIL_LOWSPEED_SNAPSHOT", lowspeed_pin().snapshot))
"""The GPU option (request key lowspeed_gpu; a request without it runs on the CPU, the page selects it when there is a GPU): the snapshot's CUDA backend with
W7's adopted speed settings for CUDA free air (PB_SPEED=auto: PB_SYNC=reads, PB_GRAPHS=on, PB_CPL_GS=cgs2,
PB_DOT=tree, PB_CPU_LAUNCH=fixed) and PB_LINE_SOLVER=pcr_split in place of its pcr (23 Dec 2026: lines of more than 512 cells
solved in interleaved parts; the same loads, faster on fine meshes); the preconditioner and k-omega stay Float64 -- the Float32 forms are
gated by the snapshot, knobs.jl SPEED_GATED_F32. The worker takes the shared GPU lock (gpu_lock.jl,
the private GPU lock) before the march and waits while another owner holds it."""
const LOWSPEED_GPU_KNOBS = ("PB_BACKEND"=>"cuda", "PB_SPEED"=>"auto", "PB_CPU_LAUNCH"=>"fixed", "PB_LINE_SOLVER"=>"pcr_split")
"The request's GPU choice: lowspeed_gpu must be a boolean when present (absent: the CPU)."
function lowspeed_gpu(flow::AbstractDict)
    haskey(flow, "lowspeed_gpu") || return false
    flow["lowspeed_gpu"] isa Bool || throw(ArgumentError("lowspeed_gpu must be boolean"))
    flow["lowspeed_gpu"]
end

"""How a point reaches the steady state (request key lowspeed_march). "steady", the default since 23 Dec 2026: the snapshot's PB_MARCH=steady
(steady_march.jl), coupled pseudo-steps with a local step, Anderson acceleration and a start from the coarsened mesh's solution. "time": the
backward-Euler march it replaced, kept for comparison; the equations, the mesh and the steady stop are the same, and so are the loads.
PB_CPL_AU=mesh: the preconditioner's factor follows the cell size (simplec_factor); lowspeed_cpl_au sets a number instead."""
const LOWSPEED_STEADY_KNOBS = ("PB_MARCH"=>"steady", "PB_CPL_AU"=>"mesh", "PB_CPL_RESTART"=>"60")
"Settings of the time march, which the steady mode does not read."
const LOWSPEED_TIME_MARCH_KEYS = ("lowspeed_turb_step_relax", "lowspeed_cpl_maxit", "lowspeed_start")
"""The request's way to the steady state: "steady" or "time". Without the key it is "steady", unless the request sets something that only the time
march has: such a request was written for the time march and stays one."""
function lowspeed_march(flow::AbstractDict)
    march = get(flow, "lowspeed_march", any(key->haskey(flow, key), LOWSPEED_TIME_MARCH_KEYS) ? "time" : "steady")
    march in ("time", "steady") || throw(ArgumentError("lowspeed_march must be steady or time"))
    march == "steady" && for key in LOWSPEED_TIME_MARCH_KEYS
        haskey(flow, key) && throw(ArgumentError("$key belongs to the low-speed time march: remove it, or set lowspeed_march = time"))
    end
    String(march)
end
"Every low-speed name that a request may use; another one is a spelling mistake and is refused, so that it cannot run as something else than meant."
const LOWSPEED_REQUEST_KEYS = ("lowspeed_march", "lowspeed_resolution", "lowspeed_gpu", "lowspeed_tu", "lowspeed_mut_ratio", "lowspeed_steady_tol",
    "lowspeed_turb_steady_tol", "lowspeed_wall_cap_s", "lowspeed_max_steps", "lowspeed_live_every", "lowspeed_initial_job_id", "lowspeed_cpl_au",
    "lowspeed_cpl_restart", "lowspeed_transition", "lowspeed_separation", "lowspeed_turb_step_tol", "lowspeed_turb_step_maxit", LOWSPEED_TIME_MARCH_KEYS...)
"Names in a resolved case only: what server.jl sets for a section with a control (lowspeed_hinge!), and the topology, which the backend chooses from the section."
const LOWSPEED_HINGE_KEYS = ("lowspeed_hinge", "lowspeed_hinge_upper", "lowspeed_hinge_lower", "lowspeed_hinge_radius")
const LOWSPEED_RESOLVED_KEYS = ("lowspeed_topology", LOWSPEED_HINGE_KEYS...)
lowspeed_check_names(flow::AbstractDict) = for key in keys(flow)
    startswith(String(key), "lowspeed_") && !(key in LOWSPEED_REQUEST_KEYS || key in LOWSPEED_RESOLVED_KEYS) &&
        throw(ArgumentError("$key is not a low-speed option; the options are $(join(LOWSPEED_REQUEST_KEYS, ", "))"))
end
"The method line of a result."
lowspeed_clock(ls) = get(ls, "march", "time") == "steady" ? "steady pseudo-steps (coupled solve, local step)" :
    "steady adaptive pseudo-time (backward Euler, maximum dt $(LOWSPEED_PSEUDO_DT) c/U)"
lowspeed_march_note(ls) = get(ls, "march", "time") == "steady" ?
    "Steady mode: coupled pseudo-steps with a local step and convergence acceleration, to the solver's own steady stop." :
    "Adaptive backward-Euler pseudo-time (requested maximum dt $(LOWSPEED_PSEUDO_DT) c/U) to the solver's own steady stop."
const LOWSPEED_PSEUDO_DT = 0.25

"Advanced preconditioner and nonlinear SST controls, recorded explicitly when a study overrides them."
function lowspeed_iteration_controls(flow::AbstractDict)
    controls=Dict{String,String}()
    for (request,knob,lo,hi) in (("lowspeed_turb_step_tol","PB_TURB_STEP_TOL",1e-12,1e-2),
                               ("lowspeed_turb_step_relax","PB_TURB_STEP_RELAX",0.05,1.),
                               ("lowspeed_cpl_au","PB_CPL_AU",0.05,1.))
        haskey(flow,request) || continue
        controls[knob]=string(_number(flow,request,0.;lo,hi))
    end
    haskey(flow,"lowspeed_turb_step_maxit") && (controls["PB_TURB_STEP_MAXIT"]=string(_integer(flow,"lowspeed_turb_step_maxit",20;lo=1,hi=500)))
    for (request,knob,default,hi) in (("lowspeed_cpl_restart","PB_CPL_RESTART",30,120),
                                      ("lowspeed_cpl_maxit","PB_CPL_MAXIT",300,10000))
        haskey(flow,request) || continue
        raw=flow[request]
        (raw isa Bool || !(raw isa Real || raw isa AbstractString)) &&
            throw(ArgumentError("$request must be an integer"))
        controls[knob]=string(_integer(flow,request,default;lo=1,hi))
    end
    controls
end
"The hardware line of a point's log: the CPU threads, or the GPU after its lock."
lowspeed_hardware(ls) = get(ls, "gpu", false) ?
    @sprintf("on the GPU (CUDA; PB_SPEED=auto, W7's adopted CUDA free-air settings; it queues for the shared GPU lock), %d CPU threads", LOWSPEED_THREADS) :
    @sprintf("on %d CPU threads", LOWSPEED_THREADS)

"Mesh presets: PB_MESH = n_foil,n_normal,dn1,growth,smooth,n_wake (sharp-edged free-air C-mesh, version 1's generator)."
const LOWSPEED_MESHES = Dict(
    "standard"=>(mesh="384,128,7e-6,1.18,80,96", le_ds=2e-4,
              label="Standard: 384 foil cells, 128 remapped normal cells, 96 cells per wake leg; first wall spacing 7e-6 c"),
    # the refined mesh of the high-lift study HL2 (23 Dec 2026): 127,232 cells
    "fine"=>(mesh="640,134,1e-6,1.20,80,128", le_ds=1e-4,
              label="Fine: 640 foil cells, 142 remapped normal cells, 128 cells per wake leg; first wall spacing 1e-6 c, leading-edge interval 1e-4 c"),
    # API-only smoke mesh for the app's own tests; coarse wall (y+ >> 1 at high Re): not a result mesh.
    "smoke"=>(mesh="64,40,1e-3,1.30,40,16", le_ds=0.0,
               label="Smoke test only: 64 foil x 40 normal cells + 2 x 16 wake, 3,840 cells, first wall spacing 1e-3 c"))
const LOWSPEED_THREADS = parse(Int, get(ENV, "AIRFOIL_LOWSPEED_THREADS", string(max(1,min(6,Sys.CPU_THREADS)))))
LOWSPEED_THREADS>=1 || throw(ArgumentError("AIRFOIL_LOWSPEED_THREADS must be positive"))
const LOWSPEED_DEFAULTS = Dict{String,Any}("lowspeed_resolution"=>"standard", "lowspeed_tu"=>0.01, "lowspeed_mut_ratio"=>10.0,
    "lowspeed_wall_cap_s"=>3600.0, "lowspeed_max_steps"=>2000, "lowspeed_live_every"=>25,
    "lowspeed_steady_tol"=>1e-6, "lowspeed_turb_steady_tol"=>1e-7)

"""Validated low-speed settings from a request's flow map (ArgumentError on a bad value). Mach is not an input.
The topology follows the section: a finite trailing edge (and every Gurney flap) is the C+H path
(lowspeed_ch_configuration), a closed one the sharp-trailing-edge path. The backend records its choice in the resolved
flow as lowspeed_topology (_lowspeed_resolve_flow); a request cannot name it."""
function lowspeed_configuration(flow::AbstractDict)
    lowspeed_check_names(flow)
    _lowspeed_ch_selected(flow) && return lowspeed_ch_configuration(flow)
    haskey(flow, "lowspeed_start") && throw(ArgumentError("lowspeed_start applies to the low-speed CFD's C+H path only (a finite trailing edge, or a Gurney flap)"))
    res = String(_get(flow, "lowspeed_resolution", LOWSPEED_DEFAULTS["lowspeed_resolution"]))
    haskey(LOWSPEED_MESHES, res) || throw(ArgumentError("lowspeed_resolution must be standard or fine (or smoke for tests)"))
    re = _number(flow, "reynolds", 3e6; lo=1e4, hi=1e8)
    tu = _number(flow, "lowspeed_tu", LOWSPEED_DEFAULTS["lowspeed_tu"]; lo=1e-6, hi=0.19)
    mr = _number(flow, "lowspeed_mut_ratio", LOWSPEED_DEFAULTS["lowspeed_mut_ratio"]; lo=1e-4, hi=1e4)
    steady_tol = _number(flow, "lowspeed_steady_tol", LOWSPEED_DEFAULTS["lowspeed_steady_tol"]; lo=1e-9, hi=1e-3)
    turb_steady_tol = _number(flow, "lowspeed_turb_steady_tol", LOWSPEED_DEFAULTS["lowspeed_turb_steady_tol"]; lo=1e-9, hi=1e-3)
    cap = _number(flow, "lowspeed_wall_cap_s", LOWSPEED_DEFAULTS["lowspeed_wall_cap_s"]; lo=30.0, hi=7200.0)
    ms = _integer(flow, "lowspeed_max_steps", LOWSPEED_DEFAULTS["lowspeed_max_steps"]; lo=1, hi=20000)
    _number(flow, "cfd_te_thickness", 0.0; lo=0.0, hi=0.05) > 0 && throw(ArgumentError(
        "the low-speed CFD uses a sharp-trailing-edge free-air C-mesh: clear the CFD trailing-edge thickness override (cfd_te_thickness) to run it"))
    live = _integer(flow, "lowspeed_live_every", LOWSPEED_DEFAULTS["lowspeed_live_every"]; lo=0, hi=1000000)
    march = lowspeed_march(flow)
    settings = Dict{String,Any}("resolution"=>res, "mesh"=>LOWSPEED_MESHES[res].mesh, "le_ds"=>LOWSPEED_MESHES[res].le_ds,
        "snapshot_interval_seconds"=>_number(flow,"snapshot_interval_seconds",600.;lo=0,hi=86400),
        "mesh_label"=>LOWSPEED_MESHES[res].label,
        "reynolds"=>re, "tu"=>tu, "mut_ratio"=>mr, "steady_tol"=>steady_tol, "turb_steady_tol"=>turb_steady_tol,
        "wall_cap"=>cap, "max_steps"=>ms, "live_every"=>live, "gpu"=>lowspeed_gpu(flow),
        "iteration_controls"=>lowspeed_iteration_controls(flow))
    march == "steady" && (settings["march"] = march)      # absent for the time march
    lowspeed_separation!(settings, flow)
    lowspeed_transition!(settings, flow)
    lowspeed_hinge!(settings, flow)
end
"The wall interval at a control's hinge on the finished mesh, in chords, by resolution."
const LOWSPEED_HINGE_DS = Dict("standard"=>1e-3, "fine"=>5e-4, "smoke"=>1e-2)
"The smoothing sweeps of a mesh with a control, by the cells along the section that it is made with (before it is refined): fewer leave leaning cells about the
hinge at 40 degrees, many more let the lines lean elsewhere. The Fine mesh of a closed trailing edge has the most cells to smooth."
lowspeed_hinge_sweeps(foil_cells) = foil_cells < 500 ? 680 : 1300
"The shortest wall cell on the control's round nose is its radius over this, where that is shorter than the interval at the hinge (at most four times shorter); the cells grow away from the hinge."
const LOWSPEED_NOSE_CELLS = 20
"""
A section with a control (server.jl sets the four numbers; without them the settings stay as they are): the station of its hinge, the station to draw the wall
cells together at on each side (the outline's corner on the side that closes, the hinge on the other; the hinge on both where they are not given), and the
radius of its nose on the side that opens (above 0 the upper side, below 0 the lower). A section need not lie between 0 and 1.
"""
function lowspeed_hinge!(settings, flow)
    haskey(flow, "lowspeed_hinge") || return settings
    settings["hinge"] = _number(flow, "lowspeed_hinge", 0.75; lo=-10.0, hi=10.0)
    for side in ("upper", "lower"); haskey(flow, "lowspeed_hinge_$side") && (settings["hinge_$side"] = _number(flow, "lowspeed_hinge_$side", 0.75; lo=-10.0, hi=10.0)); end
    if settings["resolution"] != "smoke"                          # so many would flatten the few cells of the test mesh
        mesh = split(settings["mesh"], ','); mesh[5] = string(lowspeed_hinge_sweeps(parse(Int, mesh[1]))); settings["mesh"] = join(mesh, ',')
    end
    settings["hinge_radius"] = _number(flow, "lowspeed_hinge_radius", 0.0; lo=-1.0, hi=1.0)
    settings
end
"The solver's setting that draws the wall cells of both surfaces together at the hinge; `level`: how often the mesh is still halved after it."
function lowspeed_hinge_knob(ls, level::Int=0)
    ds = LOWSPEED_HINGE_DS[ls["resolution"]]; r = get(ls, "hinge_radius", 0.0)
    nose = round(r == 0 ? ds : clamp(abs(r)/LOWSPEED_NOSE_CELLS, ds/4, ds); sigdigits=3)
    string(ls["hinge"], ",", (r > 0 ? nose : ds)*2^level, ",", (r < 0 ? nose : ds)*2^level, ls["resolution"] == "smoke" ? ",0.2" : ",0.08",
        haskey(ls, "hinge_upper") && haskey(ls, "hinge_lower") ? string(",", ls["hinge_upper"], ",", ls["hinge_lower"]) : "")
end

lowspeed_capabilities() = Dict{String,Any}("label"=>"Low-speed CFD (pressure-based, new)",
    "solver"=>"PBCav (version 2, in development, not yet validated)",
    "commit"=>haskey(ENV, "AIRFOIL_LOWSPEED_SNAPSHOT") ? "external snapshot" : lowspeed_pin().commit,
    "revision"=>haskey(ENV, "AIRFOIL_LOWSPEED_SNAPSHOT") ? "external snapshot; content is not fingerprint-checked" :
        lowspeed_snapshot() == LOWSPEED_VENDOR_SNAPSHOT ?
            get(TOML.parsefile(joinpath(@__DIR__, "..", "..", "manifests", lowspeed_pin().manifest)), "revision", lowspeed_pin().commit) : lowspeed_pin().commit,
    "snapshot"=>lowspeed_snapshot(), "available"=>isfile(joinpath(lowspeed_snapshot(), "src", "pbcav", "PBCav.jl")),
    "turbulence"=>"k-omega SST (SST-2003m), laminar ahead of the predicted transition or turbulent from the nose", "threads"=>LOWSPEED_THREADS, "gpu"=>false,
    "gpu_option"=>Dict{String,Any}("request_key"=>"lowspeed_gpu", "default"=>false, "knobs"=>Dict(LOWSPEED_GPU_KNOBS),
        "lock"=>AirfoilGPULock.LOCK_DIR, "note"=>"the page selects it when the machine has a GPU; the worker waits for the shared GPU lock and never breaks it"),
    "march_option"=>Dict{String,Any}("request_key"=>"lowspeed_march", "choices"=>["steady","time"], "default"=>"steady",
        "knobs"=>Dict(LOWSPEED_STEADY_KNOBS), "note"=>"steady: the same equations, mesh and steady stop as the time march, reached by pseudo-steps"),
    "transition_option"=>Dict{String,Any}("request_key"=>"lowspeed_transition", "choices"=>collect(LOWSPEED_TRANSITIONS), "default"=>"predicted", "needs"=>"lowspeed_march = steady; a time march is turbulent from the nose"),
    "separation_option"=>Dict{String,Any}("request_key"=>"lowspeed_separation", "choices"=>collect(LOWSPEED_SEPARATIONS), "default"=>"standard", "note"=>"corrected: SST with the change of Griffin et al. 2026 near stall, over the section only and not behind its trailing edge"),
    "mach"=>"ignored (incompressible)", "resolutions"=>Dict(k=>v.label for (k, v) in LOWSPEED_MESHES),
    "krylov"=>Dict{String,Any}("request_keys"=>["lowspeed_cpl_restart","lowspeed_cpl_maxit"],
        "restart_bounds"=>[1,120], "maxit_bounds"=>[1,10000], "true_residual_required"=>true,
        "defaults"=>Dict(route=>Dict("restart"=>restart,"maxit"=>300) for (route,restart) in
            (("steady",60),("time_sharp",120),("time_ch",60)))),
    "defaults"=>LOWSPEED_DEFAULTS)

function _lowspeed_snapshot_mismatches(snap::AbstractString, manifest::AbstractDict; vendored::Bool)
    [f for (f, h) in manifest["sha256"] if !(vendored &&
        (startswith(f, "src/pbcav/test/") || startswith(basename(f), "test_"))) &&
        (!isfile(joinpath(snap, f)) || bytes2hex(open(sha256, joinpath(snap, f))) != h)]
end

"""The snapshot's HEAD (full hash) and, unless the path was overridden for a test, the checks of the pin: HEAD at the pinned
commit and every solver file of the pin's manifest (sha256) unmodified. `override` is true when the path came from an
environment override (AIRFOIL_LOWSPEED_SNAPSHOT / AIRFOIL_LOWSPEED_CH_SNAPSHOT): then the commit is read and recorded, nothing
is compared."""
function _lowspeed_snapshot_verify(snap::AbstractString, override::Bool, what::AbstractString)
    pin = lowspeed_pin()
    isfile(joinpath(snap, "src", "pbcav", "PBCav.jl")) || throw(ArgumentError(
        "the $what snapshot is missing: $snap (create it with git worktree add --detach $snap $(pin.commit))"))
    # HEAD from the worktree's own metadata (no git executable needed): .git is "gitdir: <dir>", <dir>/HEAD the hash
    vendored = normpath(snap) == LOWSPEED_VENDOR_SNAPSHOT
    gitfile = joinpath(snap, ".git")
    head = if vendored
        String(TOML.parsefile(joinpath(@__DIR__, "..", "..", "manifests", pin.manifest))["commit"])
    elseif isfile(gitfile)
        gd = strip(replace(read(gitfile, String), "gitdir:" => ""))
        strip(read(joinpath(gd, "HEAD"), String))
    else
        strip(read(`git -C $snap rev-parse HEAD`, String))
    end
    revision = String(head)
    if !override
        startswith(head, pin.commit) || throw(ArgumentError("the $what snapshot $snap is at $head, not the pinned $(pin.commit)"))
        # every solver file must still have the content recorded when the snapshot was pinned (the pin's manifest)
        m = TOML.parsefile(joinpath(@__DIR__, "..", "..", "manifests", pin.manifest))
        m["commit"] == head || throw(ArgumentError("the snapshot manifest $(pin.manifest) is for $(m["commit"]), the snapshot is at $head"))
        changed = _lowspeed_snapshot_mismatches(snap, m; vendored)
        isempty(changed) || throw(ArgumentError("the $what snapshot $snap has modified solver files ($(join(sort(changed), ", "))); refusing to run"))
        # The vendored tree contains documented changes on top of the original
        # upstream commit. Preserve both in saved run provenance.
        vendored && (revision = String(get(m, "revision", head)))
    end
    snap, revision
end
"The snapshot's commit (full hash) and whether its tracked files are unmodified; refuses a snapshot whose HEAD is not the pin."
_lowspeed_snapshot_check() = _lowspeed_snapshot_verify(lowspeed_snapshot(), haskey(ENV, "AIRFOIL_LOWSPEED_SNAPSHOT"), "low-speed solver")

"NACA four-digit section with the CLOSED-trailing-edge thickness coefficient (-0.1036), unit chord, Selig order."
function _naca4_closed_te_dat(code::AbstractString, path::AbstractString; n::Int=601)
    occursin(r"^[0-9]{4}$", code) || throw(ArgumentError("invalid NACA four-digit code"))
    m = parse(Int, code[1:1])/100; p = parse(Int, code[2:2])/10; t = parse(Int, code[3:4])/100
    t > 0 || throw(ArgumentError("NACA $code has zero thickness"))
    beta = range(0, pi; length=n); xs = @. 0.5*(1 - cos(beta))
    yt(x) = 5t*(0.2969*sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4)
    yc(x) = m == 0 ? 0.0 : x < p ? m/p^2*(2p*x - x^2) : m/(1 - p)^2*((1 - 2p) + 2p*x - x^2)
    dyc(x) = m == 0 ? 0.0 : x < p ? 2m/p^2*(p - x) : 2m/(1 - p)^2*(p - x)
    up = [(x - yt(x)*sin(atan(dyc(x))), yc(x) + yt(x)*cos(atan(dyc(x)))) for x in xs]
    lo = [(x + yt(x)*sin(atan(dyc(x))), yc(x) - yt(x)*cos(atan(dyc(x)))) for x in xs]
    open(path, "w") do io
        println(io, "NACA $code closed-trailing-edge form (thickness coefficient -0.1036), unit chord, $(2n-1) points")
        for (x, y) in reverse(up); @printf(io, "%.12f %.12f\n", x, y); end
        for (x, y) in lo[2:end]; @printf(io, "%.12f %.12f\n", x, y); end
    end
    path
end

"""The CFD geometry the free-air C-mesh needs (a sharp trailing edge) and its recorded transform. Never silent:
NACA 0012 uses the NASA TMR sharp section file in the snapshot; other NACA four-digit sections use the closed-TE equation;
a coordinate file with a gap above 1e-8 c and at most 0.01 c uses the app's sharp-TE transform; a larger gap is refused."""
function _lowspeed_geometry(case, path::AbstractString, dir::AbstractString, snap::AbstractString)
    source = _get(case, "airfoil", Dict())
    kind = String(_get(source, "kind", "")); id = String(_get(source, "id", ""))
    if kind == "naca4" && id == "0012"
        f = joinpath(snap, "tools", "naca0012_tmr_sharp_app1201.dat")
        return f, Dict{String,Any}("transform"=>"NASA TMR NACA 0012 sharp section (the 4-digit equation extended to x = 1.00893 and scaled to unit chord, t/c 0.118972; 1,201 points)",
            "change"=>"CFD geometry change: trailing edge closed (NASA TMR NACA 0012 sharp section instead of the open-TE 4-digit equation)",
            "path"=>f, "source_te_gap"=>0.00252, "cfd_te_gap"=>0.0, "mesh_topology"=>"sharp_C")
    elseif kind == "naca4"
        f = _naca4_closed_te_dat(id, joinpath(dir, "airfoil_cfd_closed_te.dat"))
        return f, Dict{String,Any}("transform"=>"NACA $id closed-trailing-edge thickness form (coefficient -0.1036 instead of -0.1015)",
            "change"=>"CFD geometry change: trailing edge closed (NACA closed-TE thickness coefficient -0.1036)",
            "path"=>f, "source_te_gap"=>0.021*parse(Int, id[3:4])/100, "cfd_te_gap"=>0.0, "mesh_topology"=>"sharp_C")
    end
    af = CMeshGen.read_airfoil_dat(path)
    gap = hypot(af.x[1] - af.x[end], af.y[1] - af.y[end])
    gap <= 0.01 || throw(ArgumentError(@sprintf("the low-speed CFD free-air mesh needs a sharp trailing edge; this section's trailing-edge gap is %.4f c (above the 0.01 c the app will close). Refused rather than changing the geometry substantially; use XFOIL or the compressible CFD (C+H) for this section.", gap)))
    if gap <= 1e-8
        f = joinpath(dir, "airfoil_cfd.dat")
        open(f, "w") do io
            println(io, "CFD section (source points, Selig order) of ", basename(path))
            for q in reverse(eachindex(af.x)); @printf(io, "%.17g %.17g\n", af.x[q], af.y[q]); end
        end
        return f, Dict{String,Any}("transform"=>"none", "change"=>"", "path"=>f, "source_te_gap"=>gap, "cfd_te_gap"=>gap,
                                   "mesh_topology"=>"sharp_C")
    end
    f, meta = _sharp_te_geometry(path, dir)
    meta["change"] = @sprintf("CFD geometry change: trailing edge closed (%s; source gap %.5f c)", meta["transform"], gap)
    meta["mesh_topology"] = "sharp_C"
    f, meta
end

"""The section the low-speed CFD runs, for XFOIL/JXfoil in the same job (23 Oct 2026: XFOIL on the native blunt NACA 0012
gives CL 0.567 at alpha 5, on the closed/sharp section 0.542; comparing across the two sections was not like for like).
Returns a Dict (path, sha256, name, x, y in Selig order, transform, label) or throws the CFD's own refusal."""
function lowspeed_paired_geometry(case, path::AbstractString, outdir::AbstractString)
    snap, _ = _lowspeed_snapshot_check()
    dir = mkpath(joinpath(outdir, "paired_geometry"))
    f, meta = _lowspeed_geometry(case, path, dir, snap)
    q = _panel_points(f)
    Dict{String,Any}("path"=>f, "sha256"=>bytes2hex(open(sha256, f)), "name"=>q.name,
        "x"=>q.x, "y"=>q.y, "file_points"=>q.points, "stride"=>q.stride, "transform"=>meta["transform"],
        "label"=>"same closed-trailing-edge section as the low-speed CFD ($(meta["transform"]))" *
                 (q.stride > 1 ? "; every $(q.stride) of its $(q.points) points ($(length(q.x)) points) for the panel codes" : ""))
end

"The worker's input for one point (or, with mesh_only, for Create mesh: the same knobs, so the same mesh node for node)."
function _lowspeed_input(snap, head, foil, ls, alpha, dir; mesh_only::Bool=false, warm_start=nothing, trend_start=String[])
    cfg = Dict{String,Any}("snapshot"=>snap, "commit"=>head, "foil"=>replace(String(foil), '\\'=>'/'),
        "mesh"=>ls["mesh"], "le_ds"=>ls["le_ds"], "resolution"=>ls["resolution"], "tu"=>ls["tu"], "mut_ratio"=>ls["mut_ratio"],
        "dt"=>LOWSPEED_PSEUDO_DT, "steady_tol"=>ls["steady_tol"], "turb_steady_tol"=>ls["turb_steady_tol"], "max_steps"=>ls["max_steps"], "wall_cap"=>ls["wall_cap"],
        "n_outer_max"=>40, "vortex_every"=>10, "vortex_relax"=>0.5, "reynolds"=>ls["reynolds"], "alpha"=>Float64(alpha),
        "outdir"=>replace(String(dir), '\\'=>'/'), "live_every"=>ls["live_every"],
        "snapshot_interval_seconds"=>get(ls,"snapshot_interval_seconds",600.),
        "knobs"=>Dict{String,Any}(k=>v for (k, v) in LOWSPEED_W6B_KNOBS))
    get(ls, "gpu", false) && merge!(cfg["knobs"], Dict{String,Any}(LOWSPEED_GPU_KNOBS))   # the GPU (opt-in); absent: unchanged
    get(ls, "march", "time") == "steady" && merge!(cfg["knobs"], Dict{String,Any}(LOWSPEED_STEADY_KNOBS))
    merge!(cfg["knobs"],get(ls,"iteration_controls",Dict{String,String}()))
    ls["resolution"] == "standard" && merge!(cfg["knobs"], Dict{String,Any}("PB_MESH_REMAP"=>"common", "PB_MESH_REMAP_LAW"=>"128,1.12,5"))
    ls["resolution"] == "fine" && merge!(cfg["knobs"], Dict{String,Any}("PB_MESH_REMAP"=>"common", "PB_MESH_REMAP_LAW"=>"142,0,0", "PB_MESH_TE_DS"=>"5e-4"))
    haskey(ls, "hinge") && (cfg["knobs"]["PB_MESH_HINGE"] = lowspeed_hinge_knob(ls))
    warm_start === nothing || (cfg["warm_start"] = String(warm_start))
    isempty(trend_start) || (cfg["trend_start"] = trend_start)
    mesh_only && (cfg["mesh_only"] = true)
    cfg
end
"The worker script (AIRFOIL_LOWSPEED_WORKER overrides it for a development test only)."
lowspeed_worker_path() = get(ENV, "AIRFOIL_LOWSPEED_WORKER", normpath(joinpath(@__DIR__, "..", "workers", "lowspeed_worker.jl")))
_lowspeed_cmd(snap, cfg_path) = Cmd(`$(joinpath(Sys.BINDIR, Base.julia_exename())) --startup-file=no --threads=$LOWSPEED_THREADS --project=$(joinpath(snap, "src", "pbcav")) $(lowspeed_worker_path()) $cfg_path`;
    env=filter(kv -> !startswith(first(kv), "PB_") && !any(p -> startswith(first(kv), p), ("TOPO_", "TEM_", "CAV_MOVIE_")), copy(ENV)))

"""
One process for the angles of a sweep (workers/lowspeed_host.jl), so that Julia, the solver, CUDA and the compiled kernels are loaded once.
It is started by the first angle that needs it, replaced after a failed angle, and ended between two angles once it is older than
LOWSPEED_HOST_HOLD seconds, because it keeps the shared GPU lock; after a turn on the GPU the next process waits `pause` seconds, longer than
the interval at which other GPU jobs look for the lock. A test's own worker (AIRFOIL_LOWSPEED_WORKER, AIRFOIL_LOWSPEED_CH_WORKER)
always runs in a process per angle.
`trend` lists the folders of the latest two angles in a row that ended in a steady, qualified solution, the latest first (lowspeed_angle).
"""
mutable struct LowspeedSweep
    process::Any; owned::Any; input::Any; output::Any; snapshot::String; started::Float64; trend::Vector{String}; gpu::Bool; pause::Float64; pid::Int
    LowspeedSweep() = new(nothing, nothing, nothing, nothing, "", 0.0, String[], false, 90.0, -1)
end
const LOWSPEED_HOST_HOLD = 1200.0
lowspeed_host_path() = get(ENV, "AIRFOIL_LOWSPEED_HOST", normpath(joinpath(@__DIR__, "..", "workers", "lowspeed_host.jl")))      # the override is for tests
_lowspeed_sweep(backend, alphas) = backend == "lowspeed" && length(alphas) > 1 &&
    !haskey(ENV, "AIRFOIL_LOWSPEED_WORKER") && !haskey(ENV, "AIRFOIL_LOWSPEED_CH_WORKER") ? LowspeedSweep() : nothing

"The sweep's process, ready for the next angle."
function sweep_process!(s::LowspeedSweep, snap::AbstractString, gpu::Bool=false)
    if s.process !== nothing && (!process_running(s.process) || s.snapshot != snap || time() - s.started > LOWSPEED_HOST_HOLD)
        used_gpu = s.gpu; close_sweep!(s)
        used_gpu && (t = time(); while time() - t < s.pause; AirfoilJobControl.check_cancelled(); sleep(0.2); end)
    end
    s.process === nothing || return s
    cmd = _lowspeed_cmd(snap, snap); cmd = Cmd(Cmd([cmd.exec[1:end-2]; lowspeed_host_path(); String(snap); gpu ? ["gpu"] : String[]]); env=cmd.env)
    s.input = Pipe(); s.output = Pipe(); s.snapshot = String(snap); s.started = time()
    s.process = run(pipeline(AirfoilJobControl.process_command(cmd); stdin=s.input, stdout=s.output, stderr=s.output); wait=false)
    s.pid = getpid(s.process)          # kept: a process that has ended no longer tells its number, which the GPU lock needs
    s.owned = AirfoilJobControl.track!(s.process)
    close(s.input.out); close(s.output.in)          # this process writes requests and reads the answers; EOF must reach both sides
    s
end

"End the sweep's process (idempotent). Closing its input lets it finish by itself and release the GPU lock."
function close_sweep!(s::LowspeedSweep; grace::Real=20.0)
    s.process === nothing && return nothing
    p = s.process
    try close(s.input) catch end
    drain = @async try; read(s.output); catch; end
    timedwait(() -> !process_running(p), AirfoilJobControl.requested() ? 0.0 : Float64(grace); pollint=0.1)
    s.owned === nothing || AirfoilJobControl.finish!(s.owned)
    wait(p); wait(drain)
    s.pid > 0 && AirfoilGPULock.release_if_pid!(s.pid)
    s.process = s.owned = nothing; s.gpu = false; s.pid = -1
    nothing
end
close_sweep!(::Nothing) = nothing

"The saved states an angle starts from: (a single one or nothing, those of a trend). The steady mode takes a single one only as a required
initial flow: a neighbour's state costs it more steps than a fresh start. No trend with a predicted transition: its points move with the angle, and
where the layer turns turbulent k jumps by orders of magnitude between two angles, which no trend describes."
function _lowspeed_start(ls, warmdir, warm_required, sweep)
    warm = warmdir === nothing ? nothing : joinpath(warmdir, "state_checkpoint.jls")
    warm === nothing || isfile(warm) || (warm = nothing)
    warm_required && warm === nothing && throw(ArgumentError("The required saved initial-flow checkpoint is missing"))
    (warm_required || get(ls, "march", "time") != "steady") && return warm, String[]
    nothing, sweep === nothing || length(sweep.trend) < 2 || lowspeed_predicts_transition(ls) ? String[] : [replace(joinpath(d, "state_checkpoint.jls"), '\\'=>'/') for d in sweep.trend]
end

"What a sweep's log says of the next angle's start in the steady mode; the same rule as _lowspeed_start."
lowspeed_next_start(flow, sweep) = sweep !== nothing && length(sweep.trend) == 2 && lowspeed_transition_choice(flow) != "predicted" ?
    "Trend of the last two angles offered, subject to worker checks" : "Fresh start"

"""
One angle of a low-speed job. In the steady mode an angle with two solved angles before it starts from their trend. If that does not end in a
steady, qualified solution, the angle is computed again from a fresh start, so a trend never costs a result; a run that used up its time, or was
stopped, is not repeated. The solver's log tells whether the trend was used.
"""
function lowspeed_angle(case, path, flow, alpha, dir, progress, log, warmdir=nothing; warm_required::Bool=false, sweep=nothing)
    point(; kw...) = _lowspeed_point(case, path, flow, alpha, dir, progress, log, warmdir; warm_required, kw...)
    sweep === nothing && return point()
    good(p) = _next_warm_start("lowspeed", p, dir, nothing, true) !== nothing
    solverlog = joinpath(dir, "solver.log"); result = joinpath(dir, "result.toml"); failure = nothing
    p = try point(; sweep) catch err; failure = err; nothing end
    if !good(p)
        empty!(sweep.trend)
        from_trend = isfile(solverlog) && occursin("PB FREEAIR START: the trend of the angles", read(solverlog, String))
        late = isfile(result) && get(TOML.parsefile(result), "outcome", "") == "INCOMPLETE"
        if from_trend && !late && !AirfoilJobControl.requested()
            _deliver_log(log, @sprintf("Alpha %.3f deg did not reach a steady solution from the trend of the angles before it; computing it again from a fresh start.", alpha))
            first_try = mkpath(joinpath(dir, "trend_start"))                       # all its files: none may pass for the second run's
            for f in readdir(dir); f == "trend_start" || mv(joinpath(dir, f), joinpath(first_try, f); force=true); end
            progress(Dict("event"=>"fresh_start", "backend"=>"lowspeed", "alpha_deg"=>Float64(alpha)))
            p = point(; sweep)
        elseif failure !== nothing
            throw(failure)
        end
    end
    good(p) && (pushfirst!(sweep.trend, dir); length(sweep.trend) > 2 && pop!(sweep.trend))
    p
end

"""Create mesh for the low-speed backend: the worker builds the run's own mesh (PBCav's generator call and audit) and stops
before marching; about a minute (Julia start and mesh generation). Returns (mesh, metadata) like preview_mesh."""
function preview_lowspeed_mesh(path::AbstractString, flow::AbstractDict, outdir::AbstractString; source::AbstractDict=Dict())
    flow=_lowspeed_resolve_flow(source,path,flow)
    _lowspeed_ch_selected(flow) && return preview_lowspeed_ch_mesh(path, flow, outdir; source)   # Gurney flap / native base: C+H
    snap, head = _lowspeed_snapshot_check()
    ls = lowspeed_configuration(flow)
    foil, geometry = _lowspeed_geometry(Dict("airfoil"=>source), path, outdir, snap)
    cfg_path = joinpath(outdir, "lowspeed_mesh_input.toml")
    open(io -> TOML.print(io, _lowspeed_input(snap, head, foil, ls, _number(flow, "alpha_deg", 0.0; lo=-30, hi=30), outdir; mesh_only=true)),
         cfg_path, "w")
    logpath = joinpath(outdir, "lowspeed_mesh.log")
    ok = success(pipeline(_lowspeed_cmd(snap, cfg_path); stdout=logpath, stderr=logpath))
    ok && isfile(joinpath(outdir, "mesh_preview.msgpack")) ||
        throw(ErrorException("low-speed CFD mesh generation failed: $(_solver_failure_summary(logpath))"))
    mesh = AirfoilWire.decode(read(joinpath(outdir, "mesh_preview.msgpack")), :msgpack)
    meta = TOML.parsefile(joinpath(outdir, "mesh_result.toml"))
    metadata = merge(Dict{String,Any}(string(k)=>v for (k, v) in geometry), Dict{String,Any}(
        "geometry_support"=>"low-speed CFD (PBCav $(head[1:min(8,end)])) free-air sharp-TE C-mesh: $(ls["mesh_label"])",
        "mesh_cells"=>meta["mesh_cells"], "mesh_x_sha256"=>meta["mesh_x_sha256"], "mesh_y_sha256"=>meta["mesh_y_sha256"],
        "mesh_audit"=>meta["mesh_audit_line"], "mesh_gate_failures"=>meta["mesh_gate_failures"],
        "cfd_te_gap"=>geometry["cfd_te_gap"], "geometry_change"=>geometry["change"]))
    (mesh=mesh, metadata=metadata)
end

function _lowspeed_point(case, path, flow, alpha, dir, progress, log, warmdir=nothing; warm_required::Bool=false, sweep=nothing)
    flow=_lowspeed_resolve_flow(_get(case,"airfoil",Dict()),path,flow)
    _lowspeed_ch_selected(flow) && return _lowspeed_ch_point(case, path, flow, alpha, dir, progress, log, warmdir; warm_required, sweep)   # C+H path
    snap, head = _lowspeed_snapshot_check()
    ls = lowspeed_configuration(flow)
    foil, geometry = _lowspeed_geometry(case, path, dir, snap)
    isempty(geometry["change"]) || _deliver_log(log, geometry["change"] * ".")
    warm_start, trend_start = _lowspeed_start(ls, warmdir, warm_required, sweep)
    cfg = _lowspeed_input(snap, head, foil, ls, alpha, dir; warm_start, trend_start)
    lowspeed_separation_knob!(lowspeed_transition_knob!(cfg["knobs"], ls), ls)
    warm_required && (cfg["require_warm_start"]=true)
    cfg_path = joinpath(dir, "input.toml")
    open(io -> TOML.print(io, cfg), cfg_path, "w")
    _deliver_log(log, @sprintf("Starting low-speed CFD (PBCav %s, pressure-based incompressible, %s, Tu %.3g%%, mu_t/mu %.3g) %s; %s; wall cap %.0f s.",
                               head[1:min(8, end)], lowspeed_turbulence(ls), 100ls["tu"], ls["mut_ratio"], lowspeed_hardware(ls), ls["mesh_label"], ls["wall_cap"]))
    isempty(lowspeed_transition_caution(ls)) || _deliver_log(log, "Caution:" * lowspeed_transition_caution(ls))
    get(ls, "march", "time") == "steady" && _deliver_log(log, "Fast steady mode: the same equations and steady stop as the time march, reached by pseudo-steps.")
    cmd = _lowspeed_cmd(snap, cfg_path)
    started = time()
    ok = _log_process(cmd, joinpath(dir, "solver.log"), progress, log, "lowspeed", Float64(alpha);
                      residual_kind="PBCav steady residual (momentum, rho U^2/c per unit volume)",
                      every_history_row=get(ls, "march", "time") == "steady",   # a few dozen steps in all: the page shows each
                      sweep=sweep === nothing ? nothing : (sweep, snap, get(ls, "gpu", false)))
    ok && isfile(joinpath(dir, "result.toml")) ||
        throw(ErrorException("low-speed CFD worker failed: $(_solver_failure_summary(joinpath(dir,"solver.log"))); see solver.log"))
    _collect_lowspeed_output(dir, Float64(alpha), geometry, ls, time() - started)
end

"Assess PBCav's measured steady equations and load history without replacing its native stopping rule."
function _lowspeed_convergence_assessment(meta, raw; ramp_time=0.)
    number(x) = x isa Real ? Float64(x) : something(tryparse(Float64, string(x)), NaN)
    mapping = ("iteration"=>"step", "cl"=>"CL", "cd"=>"CD", "cm"=>"CM",
        "momentum"=>"steady", "k"=>"steady_k", "omega"=>"steady_w",
        "circulation"=>"Gamma_defect", "mass_net_frac"=>"flux_net")
    history = [Dict{String,Any}(key=>get(row,column,nothing) for (key,column) in mapping)
        for row in raw if ramp_time<=0 || number(get(row,"t",NaN))>=ramp_time]
    # Final metadata is the actual saved field, which need not coincide with a
    # periodically logged row. Recheck it instead of trusting a stale history.
    if !isempty(history)
        for (key, column) in ("cl"=>"cl", "cd"=>"cd", "cm"=>"cm", "momentum"=>"steady_residual",
                "k"=>"steady_k", "omega"=>"steady_w", "circulation"=>"gamma_defect", "mass_net_frac"=>"flux_net")
            history[end][key] = get(meta,column,nothing)
        end
    end
    laminar = occursin(r"\bturbulence=laminar\b", String(get(meta,"config_line","")))
    limits = Dict{String,Float64}("circulation"=>1e-6)
    missing_limits = String[]
    for (key, column) in ("momentum"=>"steady_tol", "k"=>"turb_steady_tol", "omega"=>"turb_steady_tol")
        laminar && key in ("k","omega") && continue
        limit=number(get(meta,column,NaN))
        isfinite(limit) && limit>0 ? (limits[key]=limit) : push!(missing_limits,column)
    end
    outcome=String(get(meta,"outcome","UNKNOWN"))
    report=RANSConvergence.assess(history; residual_limits=limits,
        config=RANSConvergence.Config(drag_min=-1e-5,drag_max=20.,lift_max=20.),
        solver_steady_passed=outcome=="STEADY" && isempty(missing_limits),
        physical_state_valid=all(key->isfinite(number(get(meta,key,NaN))),("cl","cd","cm")),
        failed=!(outcome in ("STEADY","REACHED","INCOMPLETE","STOPPED")),
        scope=(laminar ? "PBCav momentum steady residual" : "PBCav momentum and SST steady residuals") *
            ", circulation defect and signed mass balance; mesh independence and experimental validation are separate")
    report["solver_outcome"]=outcome
    report["mass_normalization"]="PBCav free-air rho_inf=U_inf=chord=1; flux_net/(rho_inf*U_inf*chord)"
    report["native_stop_required"]=true
    report["ramp_samples_excluded"]=length(raw)-length(history)
    report["missing_limits"]=unique(missing_limits)
    if !isempty(missing_limits)
        report["criteria_passed"]=false
        append!(report["missing"],["limit:"*key for key in unique(missing_limits)])
    end
    report["reason"]=replace(report["reason"], "complete equation convergence evidence is unavailable"=>
        "the native PBCav steady stop has not been reached or its stop limits are unavailable")
    report["criteria_passed"] && !report["converged"] && (report["reason"]=
        "Monitored residual, mass-balance and load checks passed; the native PBCav steady stop has not been reached")
    report
end

function _lowspeed_convergence_message(meta, assessment)
    titles=Dict("converged"=>"Converged", "loads_stable_flow_unsettled"=>"Loads changed little in the recent window; flow not yet converged",
        "incomplete"=>"Analysis incomplete", "failed"=>"Analysis failed")
    outcome=String(get(meta,"outcome","UNKNOWN")); steps=get(meta,"steps",0)
    ending=outcome=="STOPPED" ? "Stopped on request at step $steps; saved fields and checkpoint are retained." :
        outcome=="INCOMPLETE" ? "Wall-time limit reached at step $steps." :
        outcome=="REACHED" ? "Requested iteration/time limit reached at step $steps." : "Solver outcome $outcome at step $steps."
    refusal=String(get(meta,"refusal",""));isempty(refusal) || (ending*=" "*refusal)
    stability_caveat=assessment["status"]=="loads_stable_flow_unsettled" ?
        " Recent load stability does not establish the final CL/CD or mesh independence." : ""
    "$(titles[assessment["status"]]). $(assessment["reason"]). $ending$stability_caveat " *
        (assessment["converged"] ? "Mesh independence and experimental validation are separate." :
         "Saved fields and coefficients remain available for inspection.")
end

function _collect_lowspeed_output(dir, alpha, geometry, ls, elapsed)
    meta = TOML.parsefile(joinpath(dir, "result.toml")); laminar = lowspeed_laminar_part(meta)
    fnum(x) = x isa Real ? Float64(x) : something(tryparse(Float64, string(x)), NaN)
    mesh = AirfoilWire.decode(read(joinpath(dir, "mesh_preview.msgpack")), :msgpack)
    mesh["artifact"] = joinpath(dir, "mesh_full.msgpack"); mesh["preview_artifact"] = joinpath(dir, "mesh_preview.msgpack")
    cp = Dict{String,Any}("upper"=>Any[], "lower"=>Any[])
    for row in _csv_rows(joinpath(dir, "surface_cp.csv"))
        push!(cp[row["surface"]], [_float(row["x"]), _float(row["cp"])])
    end
    cols = collect(FullFieldArtifact.COLUMNS)
    samples = Dict(k=>Float64[] for k in cols)
    for row in _csv_rows(joinpath(dir, "field_samples.csv")), k in cols
        v = _float(row[k]); v === nothing && throw(ArgumentError("nonfinite $k in the low-speed field output"))
        push!(samples[k], v)
    end
    raw = _csv_rows(joinpath(dir, "loads_history.csv"))
    stride = max(1, ceil(Int, length(raw)/1200))
    idx = isempty(raw) ? Int[] : unique(vcat(collect(1:stride:length(raw)), length(raw)))
    history = [Dict{String,Any}("iteration"=>parse(Int, raw[k]["step"]), "residual"=>_float(raw[k]["steady"]),
        "residual_linf"=>_float(raw[k]["steady"]), "cl"=>_float(raw[k]["CL"]), "cd"=>_float(raw[k]["CD"]),
        "cm"=>_float(raw[k]["CM"]), "steady_k"=>_float(raw[k]["steady_k"]), "steady_w"=>_float(raw[k]["steady_w"]),
        "t_pseudo"=>_float(raw[k]["t"])) for k in idx]
    outcome = String(meta["outcome"])
    assessment = _lowspeed_convergence_assessment(meta,raw)
    steady = assessment["converged"]
    status = steady ? "completed" : assessment["status"]=="failed" ? "failed" : "not_converged"
    convergence = _lowspeed_convergence_message(meta,assessment)
    notes = String[
        "Low-speed CFD: version 2's incompressible pressure-based solver (PBCav, commit $(meta["commit"])), IN DEVELOPMENT and NOT YET VALIDATED.",
        lowspeed_turbulence_note(ls, laminar) * " " * lowspeed_comparison_note(ls),
        "Free air: far-field velocity with a point-vortex correction, pressure outlet; Mach is ignored (incompressible). " * lowspeed_march_note(ls),
        !isempty(get(meta,"trend_from",[])) ? @sprintf("Started from the trend of the angles %.4g and %.4g degrees.", meta["trend_from"]...) :
        isempty(String(get(meta,"warm_start_source",""))) ? "Kutta potential-flow start." :
            "Started from the previous polar angle's checked full solver state; source $(meta["warm_start_source"]).",
        "Mesh: $(ls["mesh_label"]). PBCav mesh audit reference gates: $(isempty(meta["mesh_gate_failures"]) ? "all pass" : join(meta["mesh_gate_failures"], "; ")). Grid independence is not established.",
        isempty(geometry["change"]) ? "The CFD geometry is the source section (sharp trailing edge)." : geometry["change"] * ". XFOIL uses the source section; account for the difference when comparing.",
        "Fields: the 'mach' column holds the speed |U|/U_inf (incompressible); density and temperature are 1; nut is mu_t/mu; vorticity from the solver's least-squares gradients."]
    fields = Dict{String,Any}("kind"=>"samples", "samples"=>samples, "sample_shape"=>[meta["sampled_ni"], meta["sampled_nj"]],
        "sample_stride"=>meta["sample_stride"], "artifact"=>joinpath(dir, "field_samples.csv"),
        "full_artifact"=>joinpath(dir, "field_full.msgpack"), "full_cell_count"=>meta["full_field_cells"],
        "mesh_sha256"=>meta["full_field_mesh_sha256"], "full_iteration"=>meta["full_field_iteration"],
        "speed_column"=>"mach", "hidden_quantities"=>["density", "temperature"],
        "quantity_labels"=>Dict("mach"=>"Speed |U|/U∞", "cp"=>"Pressure coefficient Cp", "pressure"=>"Pressure (p - p∞)/(ρU∞²)",
                                "u"=>"Velocity u/U∞", "v"=>"Velocity v/U∞", "vorticity"=>"Vorticity ωc/U∞", "nut"=>"Eddy viscosity ratio μt/μ"),
        "quantity_units"=>Dict("mach"=>"|U|/U∞", "cp"=>"dimensionless", "pressure"=>"ρU∞²", "u"=>"U∞", "v"=>"U∞",
                               "vorticity"=>"U∞/c", "nut"=>"μt/μ", "density"=>"ρ∞", "temperature"=>"T∞"))
    Dict{String,Any}(
        "backend"=>"lowspeed", "alpha_deg"=>alpha, "status"=>status, "convergence"=>convergence,
        "convergence_status"=>assessment["status"],
        "validation"=>"version 2 pressure-based solver in development; not yet validated",
        "geometry"=>geometry, "mesh"=>mesh, "cl"=>fnum(meta["cl"]), "cd"=>fnum(meta["cd"]), "cm"=>fnum(meta["cm"]),
        "iteration_history"=>history, "cp"=>cp, "fields"=>fields, "notes"=>notes,
        "artifacts"=>Dict("cp_csv"=>joinpath(dir, "surface_cp.csv"), "surface_csv"=>joinpath(dir, "surface.csv"),
            "native_checkpoint"=>isfile(joinpath(dir,"state_checkpoint.pbrestart")) ? joinpath(dir,"state_checkpoint.pbrestart") : nothing,
            "vtk_fields"=>isfile(joinpath(dir,"flow_fields.vtu")) ? joinpath(dir,"flow_fields.vtu") : nothing,
            "rejection_history_csv"=>joinpath(dir,"rejection_history.csv"),
            "loads_history_csv"=>joinpath(dir, "loads_history.csv"), "mesh_full"=>joinpath(dir, "mesh_full.msgpack"),
            "mesh_preview"=>joinpath(dir, "mesh_preview.msgpack"), "field_csv"=>joinpath(dir, "field_samples.csv"),
            "field_full"=>joinpath(dir, "field_full.msgpack"), "result_toml"=>joinpath(dir, "result.toml"),
            "state_checkpoint"=>isfile(joinpath(dir,"state_checkpoint.jls")) ? joinpath(dir,"state_checkpoint.jls") : nothing,
            "input_toml"=>joinpath(dir, "input.toml"), "log"=>joinpath(dir, "solver.log")),
        "diagnostics"=>Dict{String,Any}("solver"=>meta["solver"], "commit"=>meta["commit"], "snapshot"=>meta["snapshot"],
            "source_sha256"=>get(meta,"source_sha256",""),
            "solver_outcome"=>outcome, "steps"=>meta["steps"], "max_steps"=>meta["max_steps"], "wall_cap_s"=>fnum(meta["wall_cap"]),
            "warm_start_source"=>get(meta,"warm_start_source",""),
            "march_wall_seconds"=>fnum(meta["march_wall_seconds"]), "point_wall_seconds"=>elapsed, "threads"=>meta["threads"],
            "time_mode"=>"steady", "clock"=>lowspeed_clock(ls), "march"=>get(ls, "march", "time"),
            "convergence_guard"=>Dict("status"=>steady ? "solver_steady_stop" : assessment["status"], "reason"=>convergence),
            "convergence_assessment"=>assessment,
            "steady_assessment"=>assessment,
            "residual_scaled"=>fnum(meta["steady_residual"]), "residual_kind"=>"PBCav steady residual (momentum)",
            "steady_residual"=>fnum(meta["steady_residual"]), "steady_tol"=>fnum(meta["steady_tol"]),
            "steady_k"=>fnum(meta["steady_k"]), "steady_w"=>fnum(meta["steady_w"]), "turb_steady_tol"=>fnum(meta["turb_steady_tol"]),
            "cl_pressure"=>fnum(meta["cl_pressure"]), "cl_friction"=>fnum(meta["cl_friction"]),
            "cd_pressure"=>fnum(meta["cd_pressure"]), "cd_friction"=>fnum(meta["cd_friction"]),
            "circulation"=>fnum(meta["gamma"]), "circulation_defect"=>fnum(meta["gamma_defect"]),
            "mass_net_flux"=>fnum(meta["flux_net"]), "mass_step_err_max"=>fnum(meta["mass_step_err_max"]),
            "rejections"=>meta["rejections"], "mut_ratio_max"=>fnum(meta["mut_ratio_max"]),
            "yplus_median"=>fnum(meta["yplus_median"]), "yplus_max"=>fnum(meta["yplus_max"]),
            "omega_bound"=>fnum(get(meta, "omega_bound", NaN)), "omega_bound_tail"=>get(meta, "omega_bound_tail", ""),
            "reynolds"=>fnum(meta["reynolds"]), "mach"=>0.0, "freestream_tu"=>fnum(meta["tu"]), "freestream_mut_ratio"=>fnum(meta["mut_ratio"]),
            "turbulence"=>lowspeed_turbulence(ls), (laminar === nothing ? () : ("laminar_nose"=>laminar,))..., "mesh"=>meta["mesh"], "mesh_resolution"=>ls["resolution"],
            "mesh_cells"=>meta["mesh_cells"], "mesh_gates"=>meta["mesh_gates"], "mesh_gate_failures"=>meta["mesh_gate_failures"],
            "mesh_audit"=>meta["mesh_audit_line"], "mesh_topology"=>"sharp_C", "foil_file"=>meta["foil"], "foil_sha256"=>meta["foil_sha256"],
            "geometry_transform"=>geometry["transform"], "configuration"=>meta["config_line"]))
end
