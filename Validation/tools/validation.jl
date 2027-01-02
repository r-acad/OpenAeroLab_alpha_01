# validation.jl : the cases of this folder, read, recomputed and checked. Only Julia's standard library.
#   julia --startup-file=no Validation/tools/validation.jl check [case ...]    every case is complete, and every number of its result table follows from its data files
#   julia --startup-file=no Validation/tools/validation.jl write [case ...]    writes the result table into each report and, when no case is named, the list into Validation/README.md and the error bands (ERROR_BANDS.md)
#   julia --startup-file=no Validation/tools/validation.jl show <case>         prints one case's comparison point by point
# A case is a folder <area>/<case> with case.toml; the fields are described in Validation/README.md.
module Validation
using TOML, Printf

const ROOT = normpath(joinpath(@__DIR__, ".."))
const AREAS = ["low_speed" => "Low-speed sections", "controls_and_flaps" => "Controls, slats and flaps", "transonic" => "Transonic sections",
    "hydrofoil_and_cavitation" => "Hydrofoils and cavitation", "panel_method" => "Panel method (JXfoil)", "lattice_boltzmann" => "Lattice-Boltzmann solvers", "code_verification" => "Code verification (exact solutions, other codes)"]
const VERDICTS = ("AGREES", "PARTLY", "DOES NOT AGREE", "NOT SETTLED")
const MEASURES = ("difference", "percent", "mean_abs_percent", "max_abs_percent", "mean_abs", "max_abs")
const NEEDED = ("title", "area", "kind", "solver", "solver_version", "section", "conditions", "reference", "reference_kind", "limits", "tuned", "mesh_check", "reviewed", "verdict", "shows")
const NUMBER = r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$"

"A table: lines with # are remarks, the first other line names the columns. Columns of numbers come as Float64, others as text."
function table(file)
    isfile(file) || error("no file ", file)
    L = filter(l -> !isempty(strip(l)) && !startswith(strip(l), '#'), readlines(file)); isempty(L) && error("empty table ", file)
    head = strip.(split(L[1], ',')); rows = [strip.(split(l, ',')) for l in L[2:end]]
    for (k, r) in enumerate(rows); length(r) == length(head) || error(file, ": row ", k, " has ", length(r), " entries, the head ", length(head)); end
    number(s) = occursin(NUMBER, s) ? parse(Float64, s) : isempty(s) ? NaN : nothing
    Dict(String(h) => (c = [number(r[k]) for r in rows]; any(isnothing, c) ? [String(r[k]) for r in rows] : Float64.(c)) for (k, h) in enumerate(head))
end

"`y` on the straight lines through the points (`x`, `y`) at `q`; the point itself where there is one; NaN outside them and between two points further apart than `gap`."
function between(x, y, q; gap=Inf)
    here = findfirst(u -> abs(u - q) <= 1e-9, x); here === nothing || return y[here]
    o = sortperm(x); x = x[o]; y = y[o]; (q < x[1] || q > x[end]) && return NaN
    k = clamp(searchsortedlast(x, q), 1, length(x) - 1); x[k+1] - x[k] > gap + 1e-9 && return NaN
    x[k+1] == x[k] ? y[k] : y[k] + (y[k+1] - y[k])*(q - x[k])/(x[k+1] - x[k])
end

chosen(t, r, side) = haskey(r, side*"_where") ? [all(string(t[k][i]) == string(v) || (v isa Real && t[k][i] == v) for (k, v) in r[side*"_where"]) for i in 1:length(first(values(t)))] : trues(length(first(values(t))))
"The points of one comparison: place, reference, ours. One pair of numbers, or two tables joined along a column. Every row of our table (of the reference's with at = 'reference') is looked for in the other one.
Rows without a partner are left out; with `all` they stay, with NaN. Along an angle nothing is filled in between two points more than `gap` = 5 degrees apart."
function points(dir, r; all=false)
    haskey(r, "ours_value") && return [(NaN, Float64(r["reference_value"]), Float64(r["ours_value"]))]
    a = table(joinpath(dir, r["ours"])); b = table(joinpath(dir, r["reference"])); x = get(r, "x", "alpha"); xo = get(r, "ours_x", x); xr = get(r, "reference_x", x); y = r["y"]; yo = get(r, "ours_y", y); yr = get(r, "reference_y", y)
    for (t, c, f) in ((a, xo, "ours"), (a, yo, "ours"), (b, xr, "reference"), (b, yr, "reference")); haskey(t, c) || error(r["name"], ": no column ", c, " in ", r[f]); end
    ka = chosen(a, r, "ours"); kb = chosen(b, r, "reference"); ax, ay, bx, by = a[xo][ka], a[yo][ka], b[xr][kb], b[yr][kb]; lo, hi = get(r, "range", [-Inf, Inf]); gap = get(r, "gap", startswith(x, "alpha") ? 5.0 : Inf); s = get(r, "ours_scale", 1.0); t = get(r, "reference_scale", 1.0)
    q = get(r, "at", "ours") == "ours" ? [(u, between(bx, by, u; gap), v) for (u, v) in zip(ax, ay)] : [(u, v, between(ax, ay, u; gap)) for (u, v) in zip(bx, by)]
    [(u, t*v, s*w) for (u, v, w) in q if lo <= u <= hi && (all || !isnan(v) && !isnan(w))]
end
"One number for one comparison."
function value(dir, r)
    p = points(dir, r); isempty(p) && error(r["name"], ": no common points"); d = [w - v for (_, v, w) in p]; m = r["measure"]
    m in ("difference", "percent") && length(p) != 1 && error(r["name"], ": ", m, " is for one pair, there are ", length(p), " points")
    m == "difference" ? d[1] : m == "percent" ? 100d[1]/abs(p[1][2]) : m == "mean_abs" ? sum(abs, d)/length(d) : m == "max_abs" ? d[argmax(abs.(d))] :
    (e = [100*(w - v)/abs(v) for (_, v, w) in p]; m == "mean_abs_percent" ? sum(abs, e)/length(e) : m == "max_abs_percent" ? e[argmax(abs.(e))] : error("unknown measure ", m))
end
judged(r) = haskey(r, "allowed")
agrees(dir, r) = abs(value(dir, r)) <= r["allowed"]*(1 + 1e-9)
function verdict(dir, c)
    q = [agrees(dir, r) for r in c["result"] if judged(r)]; isempty(q) ? "" : all(q) ? "AGREES" : any(q) ? "PARTLY" : "DOES NOT AGREE"
end

folders() = sort([joinpath(a, c) for (a, _) in AREAS if isdir(joinpath(ROOT, a)) for c in readdir(joinpath(ROOT, a)) if isdir(joinpath(ROOT, a, c))])
load(f) = TOML.parsefile(joinpath(ROOT, f, "case.toml"))
short(x) = (a = abs(x); a == 0 ? "0" : a >= 100 ? @sprintf("%.0f", x) : a >= 10 ? @sprintf("%.1f", x) : a >= 1 ? @sprintf("%.2f", x) : a >= 0.1 ? @sprintf("%.3f", x) : a >= 1e-4 ? @sprintf("%.*f", 2 - floor(Int, log10(a)), x) : @sprintf("%.2e", x))
signed(x) = (x > 0 ? "+" : "")*short(x)

"The result table of a report."
function result_table(dir, c)
    io = IOBuffer(); println(io, "| Quantity | Reference | Ours | Difference | Allowed | |\n|---|---|---|---|---|---|")
    for r in c["result"]
        p = points(dir, r); v = value(dir, r); q = length(points(dir, r; all=true)); of = (q > length(p) ? "$(length(p)) of $q" : "$(length(p))")*" points"; u = get(r, "unit", ""); pc = occursin("percent", r["measure"]); many = length(p) > 1; un = pc ? " %" : isempty(u) ? "" : " "*u
        d = startswith(r["measure"], "mean") ? short(v)*un*" (mean of $of)" : startswith(r["measure"], "max") ? signed(v)*un*" (largest of $of)" : signed(v)*un
        e = many ? ("see figure", "see figure") : (short(p[1][2])*(isempty(u) ? "" : " "*u), short(p[1][3])*(isempty(u) ? "" : " "*u))
        println(io, "| ", r["name"], " | ", e[1], " | ", e[2], " | ", d, " | ", judged(r) ? short(r["allowed"])*un : "for information", " | ", judged(r) ? (agrees(dir, r) ? "agrees" : "**does not agree**") : "", " |")
    end
    String(take!(io))
end
function between_marks(text, name, new)
    a = "<!-- $name: written by tools/validation.jl, do not edit -->"; b = "<!-- end of $name -->"; i = findfirst(a, text); j = findfirst(b, text); (i === nothing || j === nothing) && error("the marks for ", name, " are missing: ", a, " ... ", b)
    text[1:last(i)]*"\n"*new*text[first(j):end]
end
function write_case(f)
    dir = joinpath(ROOT, f); c = load(f); p = joinpath(dir, "README.md"); t = replace(read(p, String), "\r\n" => "\n"); write(p, between_marks(t, "results", result_table(dir, c)))
end
function index(fs)
    io = IOBuffer(); C = [(f, load(f)) for f in fs]; n(v) = count(c -> c[2]["verdict"] == v, C)
    println(io, "**$(length(C)) cases:** $(n("AGREES")) agree, $(n("PARTLY")) agree in part, $(n("DOES NOT AGREE")) do not agree, $(n("NOT SETTLED")) did not settle.\n")
    for (a, name) in AREAS
        D = [(f, c) for (f, c) in C if c["area"] == a]; isempty(D) && continue; println(io, "### ", name, "\n\n| Case | Compared with | What it shows | Verdict |\n|---|---|---|---|")
        for (f, c) in D; println(io, "| [", c["title"], "](", replace(f, '\\' => '/'), "/README.md) | ", c["reference_kind"], " | ", c["shows"], " | ", c["verdict"] == "AGREES" ? "agrees" : c["verdict"] == "PARTLY" ? (q = [agrees(joinpath(ROOT, f), r) for r in c["result"] if judged(r)]; "partly ($(count(q)) of $(length(q)))") : "**"*lowercase(c["verdict"])*"**", " |"); end; println(io)
    end
    String(take!(io))
end

const PRIVATE = r"TEMP_DELETEABLE|PRIVATE_PROJECT|00_PAPERS|[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z]{2,}|[A-Z]:[\\/]"
"What is wrong with one case, as a list of sentences."
function faults(f)
    dir = joinpath(ROOT, f); w = String[]; isfile(joinpath(dir, "case.toml")) || return ["no case.toml"]
    c = try load(f) catch e; return ["case.toml cannot be read: "*first(sprint(showerror, e), 200)] end
    for k in NEEDED; haskey(c, k) || push!(w, "case.toml: no field "*k); end; isempty(w) || return w
    first(splitpath(f)) == c["area"] || push!(w, "the area in case.toml is not the folder's"); c["kind"] in ("validation", "verification") || push!(w, "kind must be validation or verification"); c["verdict"] in VERDICTS || push!(w, "unknown verdict "*c["verdict"])
    for p in ("README.md", "reference/SOURCES.md"); isfile(joinpath(dir, split(p, '/')...)) || push!(w, "no "*p); end
    for p in ("setup", "results"); d = joinpath(dir, p); isdir(d) && !isempty(readdir(d)) || push!(w, "nothing in "*p); end
    R = get(c, "result", []); isempty(R) && push!(w, "no [[result]]")
    for r in R
        haskey(r, "name") && get(r, "measure", "") in MEASURES || (push!(w, "a result needs a name and one of the measures "*join(MEASURES, ", ")); continue)
        haskey(r, "ours_value") && !haskey(r, "from") && push!(w, r["name"]*": a typed pair of numbers needs `from`, the files and places they were read from")
        try value(dir, r) catch e; push!(w, first(sprint(showerror, e), 300)) end
    end
    if isempty(w)
        v = verdict(dir, c); c["verdict"] in ("NOT SETTLED", v) || push!(w, "the verdict says $(c["verdict"]), the numbers say $(isempty(v) ? "nothing (no result has an allowed difference)" : v)")
        t = replace(read(joinpath(dir, "README.md"), String), "\r\n" => "\n"); occursin(result_table(dir, c), t) || push!(w, "the result table of README.md is not the one the data give: run `validation.jl write`")
        for m in eachmatch(r"\]\(([^)#]+)\)", t); p = m[1]; startswith(p, "http") || ispath(joinpath(dir, p)) || push!(w, "README.md points to a missing file: "*p); end
    end
    for (d, _, fs) in walkdir(dir), q in fs
        basename(d) in ("papers", "licence") && continue      # papers: reports of others, on this computer only (.gitignore); licence: texts that the owners of the data want passed on word for word
        endswith(q, r"\.(md|toml|csv|jl|sh|dat|txt)") || continue; for (n, l) in enumerate(readlines(joinpath(d, q))); m = match(PRIVATE, l); m === nothing || (push!(w, "$q line $n holds a private path or address: $(m.match)"); break); end
    end
    w
end

include("error_bands.jl")

function main(args)
    isempty(args) && (args = ["check"]); what, sel = args[1], args[2:end]; fs = isempty(sel) ? folders() : [replace(rstrip(s, '/'), r"^Validation/" => "") for s in sel]; bad = 0
    if what == "show"
        for f in fs, r in load(f)["result"]; println(r["name"], " (", r["measure"], "): ", short(value(joinpath(ROOT, f), r))); for (x, a, b) in points(joinpath(ROOT, f), r); @printf("  %10.4f  reference %12.6g  ours %12.6g  difference %+.4g (%+.2f %%)\n", x, a, b, b - a, 100(b - a)/abs(a)); end; end; return 0
    end
    what in ("check", "write") || (println("check, write or show"); return 2)
    if what == "write"
        foreach(write_case, fs); p = joinpath(ROOT, "README.md"); isempty(sel) && write(p, between_marks(replace(read(p, String), "\r\n" => "\n"), "index", index(folders()))); isempty(sel) && write_bands()
    end
    for f in fs; w = faults(f); isempty(w) ? println("ok    ", f) : (bad += 1; println("FAULT ", f); foreach(x -> println("        ", x), w)); end
    if isempty(sel) && what == "check" && bad == 0; occursin(index(fs), replace(read(joinpath(ROOT, "README.md"), String), "\r\n" => "\n")) || (bad += 1; println("FAULT the index in Validation/README.md is not up to date: run `validation.jl write`")); end
    isempty(sel) && for x in bands_faults(); bad += 1; println("FAULT error bands: ", x); end
    println(length(fs), " cases, ", bad, " with faults"); bad == 0 ? 0 : 1
end
end
abspath(PROGRAM_FILE) == @__FILE__() && exit(Validation.main(ARGS))
