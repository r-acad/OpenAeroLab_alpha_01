# W1.10 battery (11 Dec 2026): the case table of group B (REGISTRATION.md section 2), shared by jx_runs.jl, xf_runs.jl and
# read_battery.jl. A case: id, section file (in sections/), Reynolds number, Mach number, strips (x/c upper, lower; 1 = free),
# Ncrit, incidences, panels (0 = the codes' default repanelling to 160), which codes run it.
const HERE = @__DIR__
const LADSON_TMR = normpath(joinpath(HERE, "..", "..", "memory", "project_docs", "_records", "2026-10-01_naca0012", "references", "tmr_data", "CLCD_Ladson_expdata.dat"))
const LADSON_POLARS = normpath(joinpath(HERE, "..", "..", "memory", "project_docs", "_records", "2026-10-09_air_validation", "refs", "ladson_tm4074_polars_re2e6_re4e6_transcribed.txt"))
const TN2149 = joinpath(HERE, "data", "tn2149_digitised.txt")

"Ladson at Re 6e6 tripped (TMR file): grit => [(alpha, cl, cd)]"
function ladson_tmr()
    d = Dict{String,Vector{NTuple{3,Float64}}}(); cur = ""
    for l in eachline(LADSON_TMR)
        m = match(r"zone, t=\"(\d+) grit\"", l); m !== nothing && (cur = m.captures[1]; d[cur] = NTuple{3,Float64}[]; continue)
        w = split(l); (isempty(cur) || length(w) != 3 || tryparse(Float64, w[1]) === nothing) && continue
        push!(d[cur], (parse(Float64, w[1]), parse(Float64, w[2]), parse(Float64, w[3])))
    end
    d
end

"Ladson's Table IX / Table I polars (9 Oct transcription): key \"IX 2.00e6\" etc. => [(alpha, cl, cd)]"
function ladson_polars()
    d = Dict{String,Vector{NTuple{3,Float64}}}()
    for l in eachline(LADSON_POLARS)
        startswith(l, "#") && continue; w = split(l); length(w) < 5 && continue
        k = w[1] * " " * w[2]; push!(get!(d, k, NTuple{3,Float64}[]), (parse(Float64, w[3]), parse(Float64, w[5]), parse(Float64, w[4])))
    end
    d
end

"TN 2149 digitised blocks: (\"LIFT\", \"rough0\") => rows"
function tn2149()
    d = Dict{Tuple{String,String},Vector{Vector{Float64}}}(); key = nothing
    for l in eachline(TN2149)
        s = strip(l); (isempty(s) || startswith(s, "#")) && continue
        w = split(s)
        if w[1] in ("LIFT", "DRAG"); key = (String(w[1]), String(w[2])); d[key] = Vector{Float64}[]; continue; end
        w[1] == "END" && (key = nothing; continue)
        key === nothing && continue
        push!(d[key], [x == "-" ? NaN : parse(Float64, x) for x in w])
    end
    d
end

# B3 moment rows (1 Oct transcription): (label, case id, alpha, cm)
const B3_ROWS = [("IX 2.00e6", "L2t", 10.24, 0.0112), ("IX 3.99e6", "L4t", 10.19, 0.0069), ("IX 5.95e6 80 grit", "L6t", 10.12, 0.0052),
                 ("XI 6.00e6 120 grit", "L6t", 10.10, 0.0049), ("XIII 5.95e6 180 grit", "L6t", 10.18, 0.0050),
                 ("I 2.00e6 free", "L2f", 10.15, 0.0120), ("I 3.94e6 free", "L4f", 10.02, 0.0071), ("I 5.97e6 free", "L6f", 10.18, 0.0070),
                 ("I 8.86e6 free", "L9f", 10.30, 0.0080)]
# B2-F rows (Table I, 1 Oct transcription): (case id, alpha, cl, cd)
const B2F_ROWS = [("L4f", -0.04, -0.0033, 0.00659), ("L4f", 10.02, 1.0629, 0.00934), ("L6f", 0.05, 0.0040, 0.00650), ("L6f", 10.18, 1.0880, 0.01050),
                  ("L9f", -0.10, -0.0050, 0.00630), ("L9f", 10.30, 1.1150, 0.00980)]

struct Case
    id::String; file::String; re::Float64; mach::Float64; xu::Float64; xl::Float64; ncrit::Float64; alphas::Vector{Float64}; npan::Int; codes::Vector{String}
end
Case(id, file, re, mach, xu, xl, alphas; ncrit=9.0, npan=0, codes=["jx", "xf"]) = Case(id, file, re, mach, xu, xl, ncrit, sort(unique(round.(Float64.(alphas); digits=2))), npan, codes)

function cases()
    T = ladson_tmr(); P = ladson_polars()
    a6 = vcat([[r[1] for r in v] for v in values(T)]...)
    mom(id) = [r[3] for r in B3_ROWS if r[2] == id]
    f2(id) = [r[2] for r in B2F_ROWS if r[1] == id]
    ta = collect(-10.0:1.0:16.0); ts = collect(-12.0:1.0:20.0)
    C = Case[
        # B1, B2, B3: NACA 0012 (XFOIL's own file), Mach 0.15
        Case("L6t", "n0012.dat", 6.0e6, 0.15, 0.05, 0.05, a6),
        Case("L2t", "n0012.dat", 2.0e6, 0.15, 0.05, 0.05, [r[1] for r in P["IX 2.00e6"]]),
        Case("L4t", "n0012.dat", 3.99e6, 0.15, 0.05, 0.05, [r[1] for r in P["IX 3.99e6"]]),
        Case("L2f", "n0012.dat", 2.0e6, 0.15, 1.0, 1.0, [r[1] for r in P["I 2.00e6"]]),
        Case("L2f_n7", "n0012.dat", 2.0e6, 0.15, 1.0, 1.0, [r[1] for r in P["I 2.00e6"]]; ncrit=7.0, codes=["jx"]),
        Case("L2f_n11", "n0012.dat", 2.0e6, 0.15, 1.0, 1.0, [r[1] for r in P["I 2.00e6"]]; ncrit=11.0, codes=["jx"]),
        Case("L4f", "n0012.dat", 3.94e6, 0.15, 1.0, 1.0, unique(vcat(f2("L4f"), mom("L4f")))),
        Case("L6f", "n0012.dat", 5.97e6, 0.15, 1.0, 1.0, unique(vcat(f2("L6f"), mom("L6f")))),
        Case("L9f", "n0012.dat", 8.86e6, 0.15, 1.0, 1.0, unique(vcat(f2("L9f"), mom("L9f")))),
        # B4: NACA 65(2)-415, TN 2149, Re 2.2e6, Mach 0.15; rough = strips 0.05, smooth = free; flap 5 deg outlines of each code
        Case("T0r", "n652415.dat", 2.2e6, 0.15, 0.05, 0.05, ta),
        Case("T5r", "n652415_f5.dat", 2.2e6, 0.15, 0.05, 0.05, ta; codes=["jx"]),
        Case("T5r_xg", "n652415_f5_xf.dat", 2.2e6, 0.15, 0.05, 0.05, ta; codes=["xf"]),
        Case("T0s", "n652415.dat", 2.2e6, 0.15, 1.0, 1.0, ts),
        Case("T5s", "n652415_f5.dat", 2.2e6, 0.15, 1.0, 1.0, ts; codes=["jx"]),
        Case("T5s_xg", "n652415_f5_xf.dat", 2.2e6, 0.15, 1.0, 1.0, ts; codes=["xf"]),
        # cross-runs (descriptive): each code on the other's flapped outline, at alpha 0
        Case("T5r_cross_jxgeo", "n652415_f5.dat", 2.2e6, 0.15, 0.05, 0.05, [0.0]; codes=["xf"]),
        Case("T5r_cross_xfgeo", "n652415_f5_xf.dat", 2.2e6, 0.15, 0.05, 0.05, [0.0]; codes=["jx"]),
        Case("T5s_cross_jxgeo", "n652415_f5.dat", 2.2e6, 0.15, 1.0, 1.0, [0.0]; codes=["xf"]),
        Case("T5s_cross_xfgeo", "n652415_f5_xf.dat", 2.2e6, 0.15, 1.0, 1.0, [0.0]; codes=["jx"]),
        # B5: the flap-increment chain at alpha 0 (both codes on JXfoil's outlines)
        Case("c0_N0", "n66.dat", 3.0e6, 0.15, 0.01, 0.01, [0.0]), Case("c0_N5", "n66_f5.dat", 3.0e6, 0.15, 0.01, 0.01, [0.0]),
        Case("c1_N0", "n66.dat", 3.0e6, 0.15, 0.05, 0.05, [0.0]), Case("c1_N5", "n66_f5.dat", 3.0e6, 0.15, 0.05, 0.05, [0.0]),
        Case("c2_N0", "n66.dat", 3.0e6, 0.15, 1.0, 1.0, [0.0]), Case("c2_N5", "n66_f5.dat", 3.0e6, 0.15, 1.0, 1.0, [0.0]),
        Case("c3_T0", "n652415.dat", 2.2e6, 0.15, 0.01, 0.01, [0.0]), Case("c3_T5", "n652415_f5.dat", 2.2e6, 0.15, 0.01, 0.01, [0.0]),
        Case("c4_T5", "n652415_f5.dat", 2.2e6, 0.15, 0.05, 0.05, [0.0]; codes=["xf"]),      # XFOIL on JXfoil's outline (JXfoil: T5r)
        Case("c5_T0", "n652415.dat", 2.2e6, 0.15, 0.08, 0.08, [0.0]), Case("c5_T5", "n652415_f5.dat", 2.2e6, 0.15, 0.08, 0.08, [0.0]),
        Case("c6_T5", "n652415_f5.dat", 2.2e6, 0.15, 1.0, 1.0, [0.0]; codes=["xf"]),        # (JXfoil: T5s)
        # B4 hinge-height sensitivity (descriptive, JXfoil outline at y/t 0.3 and 0.7, rough, alpha 0)
        Case("h03_T5", "n652415_f5_y03.dat", 2.2e6, 0.15, 0.05, 0.05, [0.0]; codes=["jx"]),
        Case("h07_T5", "n652415_f5_y07.dat", 2.2e6, 0.15, 0.05, 0.05, [0.0]; codes=["jx"]),
    ]
    # B6: panel counts (JXfoil only, descriptive)
    for np in (120, 160, 240, 320)
        push!(C, Case("P$(np)_L6t", "n0012.dat", 6.0e6, 0.15, 0.05, 0.05, [4.0, 10.0]; npan=np, codes=["jx"]))
        push!(C, Case("P$(np)_T0r", "n652415.dat", 2.2e6, 0.15, 0.05, 0.05, [0.0]; npan=np, codes=["jx"]))
        push!(C, Case("P$(np)_T5r", "n652415_f5.dat", 2.2e6, 0.15, 0.05, 0.05, [0.0]; npan=np, codes=["jx"]))
    end
    C
end
