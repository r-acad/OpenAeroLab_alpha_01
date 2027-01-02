# figures.jl <case> ... : draws the figures a case asks for in case.toml ([[figure]] with one or more [[figure.panel]], each with [[figure.panel.series]]).
#   julia --project=third_party/JXfoil Validation/tools/figures.jl low_speed/nlf0416_re4m
# A series: file, x, y, label, role ("reference": black marks; "ours": blue line; "ours2", "other", "other2": further lines), x_scale, y_scale, where = {column = value}. Order of x as in the file.
include("validation.jl"); using CairoMakie
const V = Validation; const INK = "#191919"; const GREY = "#666666"
const LOOK = Dict("reference" => (INK, :circle, nothing), "reference2" => (GREY, :utriangle, nothing), "ours" => ("#257de0", :none, :solid), "ours2" => ("#f47230", :none, :solid), "other" => ("#00b894", :none, :dash), "other2" => ("#6a4ce2", :none, :dash))
function draw(f)
    dir = joinpath(V.ROOT, f); c = V.load(f)
    for g in get(c, "figure", [])
        P = g["panel"]; fig = Figure(size=(560length(P) + 40, 520), backgroundcolor=:white, fontsize=17); Label(fig[1, 1:length(P)], g["title"]; halign=:left, fontsize=20, color=INK, font=:bold); keys = Dict{String,Any}()
        for (k, p) in enumerate(P)
            ax = Axis(fig[2, k]; xlabel=p["xlabel"], ylabel=p["ylabel"], title=get(p, "title", ""), titlealign=:left, titlefont=:regular, xgridcolor="#ececec", ygridcolor="#ececec", yreversed=get(p, "y_reversed", false), xlabelcolor=GREY, ylabelcolor=GREY)
            hidespines!(ax, :t, :r); haskey(p, "xlim") && xlims!(ax, p["xlim"]...); haskey(p, "ylim") && (get(p, "y_reversed", false) ? ylims!(ax, p["ylim"][2], p["ylim"][1]) : ylims!(ax, p["ylim"]...))
            for s in p["series"]
                t = V.table(joinpath(dir, s["file"])); w = haskey(s, "where") ? V.chosen(t, Dict("a_where" => s["where"]), "a") : trues(length(first(values(t)))); x = t[s["x"]][w].*get(s, "x_scale", 1.0); y = t[s["y"]][w].*get(s, "y_scale", 1.0); col, mark, line = LOOK[s["role"]]
                h = line === nothing ? scatter!(ax, x, y; color=(:white, 0), strokecolor=col, strokewidth=1.8, marker=mark, markersize=10) : length(x) <= get(s, "marks_up_to", 25) ? scatterlines!(ax, x, y; color=col, linewidth=2.2, linestyle=line, markersize=7) : lines!(ax, x, y; color=col, linewidth=2.2, linestyle=line)
                get!(keys, s["label"], h)
            end
        end
        names = unique([s["label"] for p in P for s in p["series"]]); Legend(fig[3, 1:length(P)], [keys[n] for n in names], String.(names); orientation=:horizontal, framevisible=false, nbanks=length(names) > 3 ? 2 : 1, halign=:left); save(joinpath(dir, g["file"]), fig; px_per_unit=1.6); println("drawn ", f, "/", g["file"])
    end
end
foreach(draw, ARGS)
