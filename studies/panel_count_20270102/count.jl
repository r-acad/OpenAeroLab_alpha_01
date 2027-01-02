# count.jl [case numbers] : one line per solve of PLAN.md into results/<case>.csv; finished cases are skipped
using JXfoil, Printf
const P = normpath(joinpath(@__DIR__, "..", "..")); const E = joinpath(P, "memory", "project_docs", "_records", "2027-01-01_reviews", "E", "own", "e387_coords.dat")
function points(file)   # two columns, header lines skipped, turned and scaled to chord 1 on the nose-to-tail line, upper side first
    q = [parse.(Float64, split(l)[1:2]) for l in eachline(file) if length(split(l)) >= 2 && all(t -> tryparse(Float64, t) !== nothing, split(l)[1:2])]
    k = findfirst(i -> q[i][1] - q[i-1][1] < -.5, 2:length(q)); k !== nothing && (q = vcat(reverse(q[1:k]), q[k+1][1:1] == q[1][1:1] && q[k+1][2] == q[1][2] ? q[k+2:end] : q[k+1:end]))
    x = first.(q); y = last.(q); xe = (x[1] + x[end]) / 2; ye = (y[1] + y[end]) / 2; i = argmax(hypot.(x .- xe, y .- ye)); c = hypot(xe - x[i], ye - y[i]); ca = (xe - x[i]) / c; sa = (ye - y[i]) / c
    X = ((x .- x[i]) .* ca .+ (y .- y[i]) .* sa) ./ c; Y = (-(x .- x[i]) .* sa .+ (y .- y[i]) .* ca) ./ c
    sum(Y[1:i]) / i < sum(Y[i:end]) / (length(Y) - i + 1) && (reverse!(X); reverse!(Y))
    return Airfoil(splitext(basename(file))[1], X, Y)
end
n4(c) = xfoil_naca4_airfoil(c; npan = 400)
const C97 = normpath(joinpath(P, "..", "01_PUBLIC_PROJECT_REPOSITORY", "designs", "hydrofoil_C97", "positions", "position_1_points.dat"))
const N66 = joinpath(P, "TEMP_DELETEABLE", "val1", "Validation", "hydrofoil_and_cavitation", "naca66mod_9pc_wetted", "setup", "naca66mod_9pc.dat")
const SECTIONS = [("0012", () -> n4(12), 3e6, (0, 4, 8)), ("4415", () -> n4(4415), 3e6, (0, 4, 8)), ("E387", () -> load_airfoil(E), 2e5, (2, 6)),
    ("2412_flap0", () -> n4(2412), 3e6, (0, 4)), ("2412_flap+10", () -> deflect_flap(n4(2412), .75, 10.), 3e6, (0, 4)), ("2412_flap-10", () -> deflect_flap(n4(2412), .75, -10.), 3e6, (0, 4)),
    ("0012_flap+20", () -> deflect_flap(n4(12), .70, 20.), 3e6, (0, 4)), ("C97_1", () -> points(C97), 8.18e6, (0, 1)), ("N66mod9", () -> points(N66), 1.5e6, (1, 3))]
const CASES = [(s, f, re, a, t) for (s, f, re, as) in SECTIONS for a in as for t in (1.0, .05)]
const SETTINGS = [(n, c) for n in (120, 160, 240, 320, 480) for c in (.15, .6, 1.2)]
function row(f, re, a, t, n, c)
    g = repanel_airfoil(f; npan = n, cterat = c); last = hypot(g.x[1] - g.x[2], g.y[1] - g.y[2]); w = time()
    r = solve_coupled_case_viscal(g, float(a); reynolds = re, ncrit = 9., xtr_top = t, xtr_bot = t, repanel = false); w = time() - w
    v = solve_inviscid_case(g, float(a); repanel = false)
    @sprintf("%d,%.2f,%.6f,%.6f,%.6f,%.7f,%.6f,%.5f,%.4f,%.4f,%s,%.1f", n, c, last, v.cl, r.cl, r.cd, r.cm_c4, 1 - maximum(abs2, vcat(r.upper.ue, r.lower.ue)), r.top_xtr, r.bot_xtr, r.provenance.converged, w)
end
if abspath(PROGRAM_FILE) == @__FILE__
    for k in parse.(Int, ARGS)
        s, f, re, a, t = CASES[k]; out = joinpath(@__DIR__, get(ENV, "COUNT_OUT", "results"), "$(s)_$(a)_$(t < 1 ? "strips" : "free").csv"); isfile(out) && continue
        g = f(); rows = [try row(g, re, a, t, n, c) catch e; @sprintf("%d,%.2f,,,,,,,,,false,,%s", n, c, first(replace(sprint(showerror, e), r"[,\n]" => " "), 80)) end for (n, c) in SETTINGS]
        write(out * ".part", "panels,cterat,last_panel,cl_inviscid,cl,cd,cm,cp_min,xtr_top,xtr_bot,converged,seconds\n" * join(rows, "\n") * "\n"); mv(out * ".part", out); println(out); flush(stdout)
    end
end
