# W1.10: the entry script of the JXfoil / Airfoil Lab CAD verification and validation battery (REGISTRATION.md, this folder).
# Not committed (the lead's brief). Runs every group, writes the raw outputs to out/, applies the registered rules (read_battery.jl)
# and exits 0 only if every registered HIT/MISS reading is HIT.
#   julia --startup-file=no run_battery.jl [--against-reading] [--read-only] [--skip-tests]
#     --against-reading  exit 0 if every registered outcome equals the recorded reading of READING.md (the ```reading block), so a
#                        reproduction can be checked where the registered reading is a MISS (exit 1 on any difference, 2 if the
#                        reader produced no readings)
#     --read-only        re-read the outputs already in out/ (no solver run)
#     --skip-tests       leave out A1 (the JXfoil package tests, about 10 minutes) and keep out/A1_runtests.txt as it is
# At most two solver processes run at a time, each with JULIA_NUM_THREADS=1; their PIDs are appended to out/PIDS.txt.
# Also run (descriptive, not readings): the XFOIL reader's self-test against the parity wrapper (a failed self-test fails the run),
# the A3a precision diagnostic and the B5 boundary-layer diagnostic of READING.md.
# Needs: julia 1.13 on the PATH, bash (Git for Windows: only for the parity wrapper in the self-test and for nothing else), the XFOIL
# build of the private tree, the Gmsh environment of TEMP_DELETEABLE/gmsh_check (disposable: rebuild with
# `julia --project=<env> -e 'using Pkg; Pkg.add("Gmsh")'`).
using Printf, Dates
const HERE = @__DIR__
const PRIV = normpath(joinpath(HERE, "..", ".."))
const PUB = normpath(joinpath(PRIV, "..", "01_PUBLIC_PROJECT_REPOSITORY"))
const JXP = joinpath(PUB, "third_party", "JXfoil")
const XFEXE = joinpath(PRIV, "Xfoil_code_2026_10_18_BASELINE", "SCRATCH", "build", "bin", "xfoil.exe")
const PARITY = joinpath(PRIV, "validation", "jxfoil_parity_20261207")
const DUAL = joinpath(PRIV, "validation", "ks_paper_20261114", "jxfoil_dual")
const STAGE21 = joinpath(PRIV, "validation", "ks_paper_20261114", "stage21_design")
const GMSH_ENV = joinpath(PRIV, "TEMP_DELETEABLE", "gmsh_check", "env")
const GMSH_DEPOT = joinpath(PRIV, "TEMP_DELETEABLE", "gmsh_check", "depot")
const SCRATCH = joinpath(PRIV, "TEMP_DELETEABLE", "jxfoil_battery_20261211", "regen")
const SEC = joinpath(HERE, "sections")
const OUT = joinpath(HERE, "out")
const JL = joinpath(Sys.BINDIR, Sys.iswindows() ? "julia.exe" : "julia")
madrid() = Dates.format(now() - Second(3428), "HH:MM:SS")
flags = Set(ARGS)
mkpath(OUT); mkpath(joinpath(OUT, "jx")); mkpath(joinpath(OUT, "xf")); mkpath(joinpath(OUT, "cad"))
logpid(s) = open(io -> println(io, s), joinpath(OUT, "PIDS.txt"), "a")
jl(project, args...; env = Dict{String,String}()) = addenv(Cmd(`$JL --startup-file=no $(project === nothing ? String[] : ["--project=$project"]) $(collect(args))`),
                                                       "JULIA_NUM_THREADS" => "1", env...)
"Run `cmd` with stdout and stderr to `file` (append = false), record its PID, return the exit code."
function runlog(name, cmd, file; dir = HERE, append = false)
    open(file, append ? "a" : "w") do io
        p = run(pipeline(Cmd(cmd; dir = dir, ignorestatus = true); stdout = io, stderr = io); wait = false)
        logpid(@sprintf("run_battery %s: %s pid %d started %s Madrid", madrid(), name, getpid(p), madrid()))
        wait(p); p.exitcode
    end
end
"XFOIL with the commands on stdin (the native executable; used for the coordinate files only)."
function xfoil(cmds, dir, log)
    open(log, "w") do io
        run(pipeline(Cmd(`$XFEXE`; dir = dir, ignorestatus = true); stdin = IOBuffer(cmds), stdout = io, stderr = io))
    end
end

if !("--read-only" in flags)
    println("W1.10 battery, start ", madrid(), " Madrid")
    # 0. the state of the software under test
    open(joinpath(OUT, "git_state.txt"), "w") do io
        println(io, "public HEAD ", readchomp(`git -C $PUB rev-parse HEAD`))
        st = readchomp(`git -C $PUB status --porcelain -- third_party/JXfoil apps/airfoil_web/src/geometry`)
        println(io, "git status of third_party/JXfoil and apps/airfoil_web/src/geometry: ", isempty(st) ? "clean" : "\n" * st)
        println(io, "written ", madrid(), " Madrid")
    end
    # 1. the coordinate files: regenerated in the scratch folder and compared byte for byte with the registered ones in sections/
    rm(SCRATCH; force = true, recursive = true); mkpath(SCRATCH)
    xfoil("NACA 0012\nPPAR\nN 280\n\n\nSAVE n0012.dat\n\nQUIT\n", SCRATCH, joinpath(SCRATCH, "xf_naca.log"))
    runlog("sections.jl", jl(JXP, "sections.jl", SCRATCH, joinpath(PRIV, "tools", "naca66mod312_a08.dat")), joinpath(SCRATCH, "sections.txt"))
    for s in ("n0012", "n652415", "n66"), d in (5, -5, 10)
        t = d < 0 ? "m$(abs(d))" : "$(d)"
        xfoil("LOAD $s.dat\nGDES\nFLAP\n0.75\n999\n0.5\n$d\nX\n\nSAVE $(s)_f$(t)_xf.dat\n\nQUIT\n", SCRATCH, joinpath(SCRATCH, "$(s)_f$(t)_xf.log"))
    end
    open(joinpath(OUT, "sections_regen.txt"), "w") do io
        for f in sort(filter(f -> endswith(f, ".dat"), readdir(SEC)))
            g = joinpath(SCRATCH, f)
            println(io, f, ": ", isfile(g) && read(g) == read(joinpath(SEC, f)) ? "identical" : "DIFFERENT")
        end
    end
    # 2. A1 (alone: it compiles and runs the whole package test set)
    if !("--skip-tests" in flags)
        open(joinpath(OUT, "A1_runtests.txt"), "w") do io; println(io, "start ", madrid(), " Madrid"); end
        ec = runlog("A1 runtests", jl(JXP, joinpath(JXP, "test", "runtests.jl")), joinpath(OUT, "A1_runtests.txt"); append = true)
        open(io -> (println(io, "exit ", ec); println(io, "end ", madrid(), " Madrid")), joinpath(OUT, "A1_runtests.txt"), "a")
    end
    # 3. A4 and the rest, two processes at a time
    last_iter = joinpath(STAGE21, "opt", "k22_m015a", sort(filter(f -> occursin(r"^iter_\d+\.jls$", f), readdir(joinpath(STAGE21, "opt", "k22_m015a"))))[end])
    cad = joinpath(OUT, "cad")
    triples = String[]
    for s in ("s1", "s2"), sp in (0, 500), ext in ("stp", "igs")
        push!(triples, joinpath(cad, "$s.nurbs.json"), joinpath(cad, "$(s)_span$(sp).$ext"), string(sp))
    end
    for sp in (0, 500), ext in ("stp", "igs")
        push!(triples, joinpath(cad, "s3_span$(sp).nurbs.json"), joinpath(cad, "s3_span$(sp).$ext"), string(sp))
    end
    jobs = [
        ("jx part 1", [(jl(JXP, "jx_runs.jl", SEC, OUT, "part=1"), joinpath(OUT, "jx_part1.log"))]),
        ("jx part 2", [(jl(JXP, "jx_runs.jl", SEC, OUT, "part=2"), joinpath(OUT, "jx_part2.log"))]),
        ("xf B and A2", [(jl(nothing, "xf_runs.jl", "selftest", SEC), joinpath(OUT, "xf_selftest.txt")),
                         (jl(nothing, "xf_runs.jl", "B", SEC, OUT), joinpath(OUT, "xf_B.log")), (jl(nothing, "xf_runs.jl", "A2", PARITY, OUT), joinpath(OUT, "xf_A2.log"))]),
        ("diagnostics (descriptive)", [(jl(JXP, "a3a_precision.jl"), joinpath(OUT, "A3a_precision.txt")),
                                       (jl(nothing, "b5_boundary_layer.jl", SEC, joinpath(PRIV, "TEMP_DELETEABLE", "jxfoil_battery_20261211", "bl")), joinpath(OUT, "B5_boundary_layer.txt"))]),
        ("A2 JXfoil", [(jl(JXP, joinpath(PARITY, "battery.jl"), joinpath(PARITY, "sections"), joinpath(PARITY, "cases.txt")), joinpath(OUT, "A2_ft_jx.txt")),
                       (jl(JXP, joinpath(PARITY, "battery_mach.jl"), joinpath(PARITY, "sections"), joinpath(PARITY, "cases_mach.txt")), joinpath(OUT, "A2_mach_jx.txt"))]),
        ("A3 and A4", [(jl(JXP, joinpath(DUAL, "test_inviscid.jl")), joinpath(OUT, "A3_inviscid.txt")),
                       (jl(JXP, joinpath(DUAL, "test_viscous.jl"), "naca", "4"), joinpath(OUT, "A3_viscous_a4.txt")),
                       (jl(JXP, joinpath(DUAL, "test_viscous.jl"), "naca", "10"), joinpath(OUT, "A3_viscous_a10.txt")),
                       (jl(JXP, "flap_geometry.jl", SEC), joinpath(OUT, "A4_flap_geometry.txt"))]),
        ("C", [(jl(JXP, "cad_export.jl", SEC, OUT), joinpath(OUT, "C_export.txt")),
               (jl(JXP, joinpath(STAGE21, "nurbs_definition.jl"), "from-iteration", last_iter, joinpath(cad, "s3_span0"), "chord=1000", "span=0"), joinpath(OUT, "C_s3_span0.txt")),
               (jl(JXP, joinpath(STAGE21, "nurbs_definition.jl"), "from-iteration", last_iter, joinpath(cad, "s3_span500"), "chord=1000", "span=500"), joinpath(OUT, "C_s3_span500.txt")),
               (jl(GMSH_ENV, "cad_roundtrip.jl", triples...; env = Dict("JULIA_DEPOT_PATH" => GMSH_DEPOT)), joinpath(OUT, "C_roundtrip.txt"))]),
    ]
    status = Dict{String,Vector{Int}}()
    asyncmap(jobs; ntasks = 2) do (name, steps)
        println(madrid(), " start ", name); flush(stdout)
        status[name] = [runlog(name, c, f) for (c, f) in steps]
        println(madrid(), " done ", name, ": exit codes ", status[name]); flush(stdout)
    end
    runlog("plot_battery.jl", jl(JXP, "plot_battery.jl", OUT), joinpath(OUT, "plot.log"))
    println("runs finished ", madrid(), " Madrid")
end

# 4. the reading (readings.txt is removed first: the reader writes it at its end, so a reader that fails leaves none, never a stale one)
rm(joinpath(OUT, "readings.txt"); force = true)
ec = runlog("read_battery.jl", jl(nothing, "read_battery.jl", OUT), joinpath(OUT, "read.log"))
isfile(joinpath(OUT, "readings.txt")) || (print(read(joinpath(OUT, "read.log"), String)); println("the reader wrote no readings.txt: FAIL"); exit(2))
print(read(joinpath(OUT, "read.log"), String))
regen = isfile(joinpath(OUT, "sections_regen.txt")) ? read(joinpath(OUT, "sections_regen.txt"), String) : ""
occursin("DIFFERENT", regen) && (println("the coordinate files did NOT reproduce:\n", regen); ec = 1)
selftest = isfile(joinpath(OUT, "xf_selftest.txt")) && occursin("SELFTEST PASS", read(joinpath(OUT, "xf_selftest.txt"), String))
selftest || (println("the XFOIL reader's self-test against the parity wrapper did not pass (out/xf_selftest.txt)"); ec = 1)
if "--against-reading" in flags
    t = read(joinpath(HERE, "READING.md"), String)
    m = match(r"```reading\n(.*?)```"s, t); m === nothing && error("READING.md has no ```reading block")
    rec = Dict{Tuple{String,String},String}()
    for l in split(m.captures[1], '\n'); w = strip.(split(l, '|')); length(w) >= 3 && (rec[(w[1], w[2])] = w[3]); end
    now_ = Dict{Tuple{String,String},String}()
    for l in eachline(joinpath(OUT, "readings.txt")); w = strip.(split(l, '|')); w[4] == "registered" && (now_[(w[1], w[2])] = w[3]); end
    diff = [(k, get(rec, k, "absent"), get(now_, k, "absent")) for k in union(keys(rec), keys(now_)) if get(rec, k, "") != get(now_, k, "")]
    println(isempty(diff) ? "every registered outcome equals the recorded reading ($(length(now_)) readings)" : "outcomes that differ from READING.md:")
    for d in diff; println("  ", d[1][1], " (", d[1][2], "): recorded ", d[2], ", now ", d[3]); end
    exit(isempty(diff) && !occursin("DIFFERENT", regen) && selftest ? 0 : 1)
end
exit(ec)
