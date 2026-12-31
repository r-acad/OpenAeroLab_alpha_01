# W1.10 battery, the native XFOIL side. Each session sends the command sequence of the parity wrapper xfoil_case.sh (LOAD, PANE, VISC,
# MACH, ITER 400, VPAR, XTR, the ALFA list, QUIT; seq mode; 300 s limit per session) to the executable and reads its output, line by
# line as it comes, with the wrapper's awk rules written here in Julia (deviation D9 of READING.md). The one change: the wrapper takes
# alpha and C_L from lines matching " a = ", and XFOIL prints "a =-10.000" for alpha <= -10 (no blank), so the wrapper kept the previous
# alpha and C_L for those points and paired them with the new C_m and C_D; here the fields are read after "a", "CL", "Cm" and "CD"
# whatever the spacing. Fields are converted to numbers as awk does (leading number, else 0: a NaN prints as 0). XFOIL's standard
# error carries only the end-of-input message and is not read.
#   julia --startup-file=no xf_runs.jl B  <sections dir> <out dir>    group B cases of cases.jl that XFOIL runs -> <out>/xf/<id>.txt;
#        each polar as two sessions from the incidence nearest 0, one up and one down (REGISTRATION section 0)
#   julia --startup-file=no xf_runs.jl A2 <parity dir> <out dir>      A2: cases.txt (Mach 0) and cases_mach.txt, each line one session
#        with its incidences in the line's order, as on 7 Dec -> <out>/A2_ft_xf.txt, <out>/A2_mach_xf.txt
#   julia --startup-file=no xf_runs.jl selftest <sections dir>        the reader against the wrapper on two sessions, one crossing -10 deg
# The executable is used unchanged. The 300 s limit is wall-clock time, so where a session reaches it (a cascade of NaN messages in
# XFOIL's transition check prints millions of lines) the last incidence it reaches depends on the machine's load, as with the wrapper.
using Printf
const XFEXE = normpath(joinpath(@__DIR__, "..", "..", "Xfoil_code_2026_10_18_BASELINE", "SCRATCH", "build", "bin", "xfoil.exe"))
const WRAP = normpath(joinpath(@__DIR__, "..", "jxfoil_parity_20261207", "xfoil_case.sh"))
const LIMIT = 300.0                                     # s per session, the wrapper's `timeout 300`
fmt(x) = (s = @sprintf("%.6g", x); s)
commands(file, re, m, xu, xl, alphas) = "LOAD $file\n\nPANE\nOPER\nVISC $(@sprintf("%.0f", re))\nMACH $(fmt(m))\nITER 400\nVPAR\n" *
                                        "XTR $(fmt(xu)) $(fmt(xl))\n\n" * join(("ALFA $(fmt(a))\n" for a in alphas)) * "QUIT\n"
const RE_A = r"\ba\s*=\s*(\S+)\s+CL\s*=\s*(\S+)"        # the wrapper: / a = /{a=$3; cl=$6}, blind to "a =-10.000"
const RE_M = r"Cm\s*=\s*(\S+)\s+CD\s*=\s*(\S+)"         # the wrapper: /CD =/{cm=$3; cd=$6}
awknum(s) = (m = match(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?", s); m === nothing ? 0.0 : parse(Float64, m.match))
"The state of the wrapper's awk program."
mutable struct Awk
    a::String; cl::String; cm::String; cd::String; x1::String; x2::String; it::Int; fail::Bool; nan::Int; lines::Vector{String}
end
Awk() = Awk("", "", "", "", "", "", 0, false, 0, String[])
"One output line through the awk rules: a result line at each OPER prompt that follows at least one iteration."
function feed!(s::Awk, l::AbstractString)
    (mt = match(RE_A, l)) !== nothing && (s.a = mt[1]; s.cl = mt[2])
    (mt = match(RE_M, l)) !== nothing && (s.cm = mt[1]; s.cd = mt[2])
    if occursin(r"Side 1 .*transition at", l); w = split(l); s.x1 = w[end-1]; end
    if occursin(r"Side 2 .*transition at", l); w = split(l); s.x2 = w[end-1]; end
    occursin("rms:", l) && (s.it += 1)
    occursin("VISCAL:  Convergence failed", l) && (s.fail = true)
    occursin("TRCHEK2", l) && (s.nan += 1)
    if occursin(".OPERv", l)
        s.it > 0 && push!(s.lines, rstrip(@sprintf("a %7.3f  CL %7.4f  Cm %7.4f  CD %8.5f  xtr %6.4f %6.4f  it %3d %s%s",
                                                   awknum(s.a), awknum(s.cl), awknum(s.cm), awknum(s.cd), awknum(s.x1), awknum(s.x2),
                                                   s.it, s.fail ? "NOT CONVERGED" : "", s.nan > 0 ? "  (NaN in the transition check: $(s.nan))" : "")))
        s.it = 0; s.fail = false; s.nan = 0
    end
    s
end
parse_session(out::AbstractString) = (s = Awk(); foreach(l -> feed!(s, l), split(out, '\n')); s.lines)
"One XFOIL session, its output read line by line as it is written; stopped at LIMIT seconds (the wrapper's timeout)."
function run_session(dir, file, re, m, xu, xl, alphas)
    s = Awk()
    p = open(pipeline(Cmd(`$XFEXE`; dir = dir, ignorestatus = true); stderr = devnull), "r+")
    t = Timer(_ -> process_running(p) && kill(p), LIMIT)
    # the commands go in from their own task: closing a pipe's write end on Windows waits until XFOIL has read every command, which it
    # does only as it works through them, so reading its output must not wait for that (a sequential write-close-read deadlocks once the
    # output fills the pipe)
    w = @async try write(p, commands(file, re, m, xu, xl, alphas)); closewrite(p) catch end
    for l in eachline(p); feed!(s, l); end
    wait(p); close(t); wait(w)
    s.lines
end
"One session: the 'a ...' lines, keyed by alpha."
function session(dir, file, re, m, xu, xl, alphas)
    d = Dict{Float64,String}()
    for l in run_session(dir, file, re, m, xu, xl, alphas)
        d[round(parse(Float64, split(l)[2]); digits = 2)] = l
    end
    d
end
mode = ARGS[1]
if mode == "B"
    include(joinpath(@__DIR__, "cases.jl"))
    sdir = ARGS[2]; odir = joinpath(ARGS[3], "xf"); mkpath(odir)
    for c in cases()
        "xf" in c.codes || continue
        t0 = time(); a = c.alphas; anchor = a[argmin(abs.(a))]
        up = sort(a[a .>= anchor]); down = vcat(anchor, sort(a[a .< anchor]; rev = true))
        d = session(sdir, c.file, c.re, c.mach, c.xu, c.xl, up)
        if length(down) > 1
            dd = session(sdir, c.file, c.re, c.mach, c.xu, c.xl, down)
            for (k, v) in dd; k == anchor || (d[k] = v); end
        end
        open(joinpath(odir, c.id * ".txt"), "w") do io
            @printf(io, "# %s %s Re %.4g Mach %.3f xtr %.4f %.4f Ncrit 9 panels 160 (XFOIL PANE)  (XFOIL, sessions up from %.2f and down, %.1f s)\n",
                    c.id, c.file, c.re, c.mach, c.xu, c.xl, anchor, time() - t0)
            for x in a
                println(io, haskey(d, x) ? d[x] : @sprintf("a %7.3f  MISSING (no output from the session)", x))
            end
        end
        @printf("%s: %d of %d points printed, %d not converged, %.1f s\n", c.id, length(d), length(a), count(v -> occursin("NOT CONVERGED", v), values(d)), time() - t0)
        flush(stdout)
    end
elseif mode == "A2"
    pdir = ARGS[2]; sdir = joinpath(pdir, "sections"); mkpath(ARGS[3])
    for (cf, of, hasm) in (("cases.txt", "A2_ft_xf.txt", false), ("cases_mach.txt", "A2_mach_xf.txt", true))
        open(joinpath(ARGS[3], of), "w") do io
            for line in eachline(joinpath(pdir, cf))
                w = split(line); isempty(w) && continue
                sec = w[1] * ".dat"; re = parse(Float64, w[2]); k = hasm ? 3 : 2
                m = hasm ? parse(Float64, w[3]) : 0.0; xu = parse(Float64, w[k+1]); xl = parse(Float64, w[k+2]); as = parse.(Float64, w[k+3:end])
                d = session(sdir, sec, re, m, xu, xl, as)
                println(io, "# ", line)
                for x in as
                    println(io, get(d, round(x; digits = 2), @sprintf("a %7.3f  MISSING (no output from the session)", x)))
                end
                flush(io)
            end
        end
        println(of, " written")
    end
elseif mode == "selftest"
    # the reader against the wrapper on the same commands: identical lines on a session that stays above -10 deg; on one that crosses
    # it, the same number of lines with the same C_m, C_D, transition and iteration fields, the wrapper's alpha and C_L stale below -10
    sdir = ARGS[2]; ok = true
    wrap(as) = [rstrip(l) for l in split(read(Cmd(`bash $WRAP n652415.dat 2200000 0.15 1 1 seq $(fmt.(as))`; dir = sdir), String), '\n') if startswith(l, "a ")]
    for (as, crosses) in (([0.0, -3.0, -6.0, -9.0], false), ([0.0, -3.0, -6.0, -9.0, -10.0, -11.0, -12.0], true))
        w = wrap(as); j = run_session(sdir, "n652415.dat", 2.2e6, 0.15, 1.0, 1.0, as)
        same = length(w) == length(j) && (crosses ? all(split(w[k])[5:end] == split(j[k])[5:end] for k in eachindex(w)) : w == j)
        println(crosses ? "session to -12 deg" : "session to -9 deg", ": wrapper ", length(w), " lines, reader ", length(j), " lines; ",
                crosses ? "C_m, C_D, xtr, it fields equal: " : "lines identical: ", same)
        for k in eachindex(w); println("  wrapper: ", w[k]); println("  reader:  ", get(j, k, "")); end
        global ok &= same
    end
    println(ok ? "SELFTEST PASS" : "SELFTEST FAIL"); exit(ok ? 0 : 1)
else
    error("mode B, A2 or selftest")
end
