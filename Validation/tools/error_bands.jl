# error_bands.jl : how far our results lie from measurements, by solver and quantity. Part of validation.jl (`check` and `write` without a case name do it too).
# error_bands.toml lists the comparisons; every number comes from the data files of their pages. Written: ERROR_BANDS.md and the numbers Airfoil Lab shows.
const BANDS = joinpath(ROOT, "error_bands.toml"); const BANDS_PAGE = joinpath(ROOT, "ERROR_BANDS.md")
const BANDS_APP = normpath(joinpath(ROOT, "..", "apps", "airfoil_web", "static", "scripts", "error_bands.js"))
const SHARE = 0.8      # the range is made for four new sections in five

"The value that Student's t with `n` degrees of freedom stays below with probability `p` > 0.5 (the density becomes cos^(n-1) with t = sqrt(n) tan)."
function student(n, p)
    area(a, b) = (m = 2000; h = (b - a)/m; h/3*sum((k in (0, m) ? 1 : isodd(k) ? 4 : 2)*cos(a + k*h)^(n - 1) for k in 0:m)); half = area(0.0, pi/2); lo, hi = 0.0, pi/2
    for _ in 1:60; c = (lo + hi)/2; 0.5 + area(0.0, c)/2half < p ? (lo = c) : (hi = c); end
    sqrt(n)*tan((lo + hi)/2)
end
mean_(v) = sum(v)/length(v)
spread_(v) = (m = mean_(v); sqrt(sum(abs2, v .- m)/(length(v) - 1)))
"The range for one more section: mean and spread of `v` with the uncertainty of both; nothing with fewer than five."
function new_range(v)
    n = length(v); n < 5 && return nothing
    w = student(n - 1, (1 + SHARE)/2)*spread_(v)*sqrt(1 + 1/n); (mean_(v) - w, mean_(v) + w)
end

"The comparison on the page `c` whose name is `name` or, if there is none, the only one that begins with it."
function comparison(page, c, name)
    i = findall(r -> r["name"] == name, c["result"]); isempty(i) && (i = findall(r -> startswith(r["name"], name), c["result"]))
    length(i) == 1 || error("error_bands.toml: ", page, " has ", length(i), " comparisons with the name ", name); c["result"][i[1]]
end
"The signed errors of one entry, each with its section."
function errors_of(e, percent)
    dir = joinpath(ROOT, e["page"]); r = comparison(e["page"], load(e["page"]), e["result"]); p = points(dir, r); isempty(p) && error("error_bands.toml: ", e["page"], ", ", e["result"], ": no points")
    d = [percent ? 100*(w - v)/abs(v) : w - v for (_, v, w) in p]; haskey(e, "by") || return [(e["section"], x) for x in d]
    t = table(joinpath(dir, r["ours"])); k = chosen(t, r, "ours"); place = t[get(r, "ours_x", get(r, "x", "alpha"))][k]; label = string.(t[e["by"]][k]); only = get(e, "only", nothing)
    q = [(label[something(findfirst(==(x), place))], y) for ((x, _, _), y) in zip(p, d)]; only === nothing && return q
    for s in only; any(a -> a[1] == s, q) || error("error_bands.toml: ", e["page"], ", ", e["result"], ": no section ", s); end
    filter(a -> a[1] in only, q)
end
"One band: the sections, each with its mean error, its number of values, whether it is a lower bound, and its pages."
function band(b)
    S = Dict{String,Any}(); order = String[]
    for e in b["from"], (s, x) in errors_of(e, b["percent"])
        haskey(S, s) || (push!(order, s); S[s] = (v=Float64[], atleast=Ref(false), pages=String[])); push!(S[s].v, x); get(e, "atleast", false) && (S[s].atleast[] = true); e["page"] in S[s].pages || push!(S[s].pages, e["page"])
    end
    u = [(section=s, error=mean_(S[s].v), values=length(S[s].v), atleast=S[s].atleast[], pages=S[s].pages) for s in order]; v = [x.error for x in u]
    (; id=b["id"], solver=b["solver"], quantity=b["quantity"], setting=b["setting"], percent=b["percent"], unit=b["percent"] ? "%" : b["unit"], units=sort(u; by=x -> x.error), low=minimum(v), high=maximum(v), worst=(w = reduce(vcat, [S[s].v for s in order]); w[argmax(abs.(w))]), mean=mean_(v), range=new_range(v), left_out=get(b, "left_out", []))
end
bands() = (B = TOML.parsefile(BANDS)["band"]; allunique(b["id"] for b in B) || error("error_bands.toml: two bands with one id"); band.(B))
"Each section left out in turn: how often the range from the others holds it. (held, asked)"
function held_by_others(B)
    held = asked = 0
    for b in B, k in eachindex(b.units); v = [x.error for (j, x) in enumerate(b.units) if j != k]; r = new_range(v); r === nothing && continue; asked += 1; held += r[1] <= b.units[k].error <= r[2]; end
    (held, asked)
end

digits_(b) = b.percent ? 0 : b.unit == "degrees" ? 1 : 2
number(x, d) = (y = round(x; digits=d); y == 0 ? "0" : (y > 0 ? "+" : "-")*(d == 0 ? string(Int(abs(y))) : string(abs(y))))
span(a, c, b) = (d = digits_(b); p = number(a, d); q = number(c, d); (p == q ? p : p*" to "*q)*" "*b.unit)
function bands_table(B)
    io = IOBuffer(); h, a = held_by_others(B)
    for s in unique(b.solver for b in B)
        println(io, "### ", s, "\n\n| Quantity | Setting | Sections compared | Errors of the sections | Mean | Worst single point | For a new section, four times in five |\n|---|---|---:|---|---:|---:|---|")
        for b in B; b.solver == s || continue
            println(io, "| ", b.quantity, " | ", b.setting, " | ", length(b.units), " | ", span(b.low, b.high, b), " | ", number(b.mean, digits_(b)), " ", b.unit, " | ", number(b.worst, digits_(b)), " ", b.unit, " | ", b.range === nothing ? "too few to say" : span(b.range..., b), " |")
        end; println(io)
    end
    println(io, "**Test of the ranges:** each section was left out in turn and looked for in the range made from the others. It lay inside in $h of $a cases ($(round(Int, 100h/a)) %; 80 % is what the ranges are made for).\n\n### What each row rests on\n")
    for b in B
        println(io, "**", b.solver, ", ", b.quantity, "; ", b.setting, ".** ", join([x.section*" "*(x.atleast ? "at least " : "")*number(x.error, b.percent ? 1 : digits_(b) + 1)*" ("*join(["[page]($p/README.md)" for p in x.pages], ", ")*")" for x in b.units], "; "), ".")
        isempty(b.left_out) || println(io, "\nLeft out: ", join([x["what"]*": "*x["why"] for x in b.left_out], "; "), "."); println(io)
    end
    String(take!(io))
end
quoted(s) = "\""*replace(s, "\\" => "\\\\", "\"" => "\\\"")*"\""
function bands_script(B)
    io = IOBuffer(); println(io, "/* Written by Validation/tools/validation.jl from the comparisons in Validation/ (ERROR_BANDS.md); do not edit. Errors: ours less measured. range: for a new section, four times in five; null with fewer than five sections. */\nconst ERROR_BANDS = {")
    n(x) = string(round(x; digits=3))
    for b in B; println(io, "  ", b.id, ": {percent:", b.percent, ", unit:", quoted(b.unit), ", setting:", quoted(b.setting), ", sections:", length(b.units), ", low:", n(b.low), ", high:", n(b.high), ", mean:", n(b.mean), ", range:", b.range === nothing ? "null" : "["*n(b.range[1])*","*n(b.range[2])*"]", "},"); end
    println(io, "};"); String(take!(io))
end
lf(p) = replace(read(p, String), "\r\n" => "\n")
function write_bands()
    B = bands(); write(BANDS_PAGE, between_marks(lf(BANDS_PAGE), "bands", bands_table(B))); isdir(dirname(BANDS_APP)) && write(BANDS_APP, bands_script(B)); nothing
end
"What is wrong with the written bands, as a list of sentences."
function bands_faults()
    w = String[]; B = try bands() catch e; return [first(sprint(showerror, e), 400)] end
    isfile(BANDS_PAGE) && occursin(bands_table(B), lf(BANDS_PAGE)) || push!(w, "ERROR_BANDS.md is not what the data give: run `validation.jl write`")
    isdir(dirname(BANDS_APP)) && !(isfile(BANDS_APP) && lf(BANDS_APP) == bands_script(B)) && push!(w, "the app's error_bands.js is not what the data give: run `validation.jl write`")
    w
end
