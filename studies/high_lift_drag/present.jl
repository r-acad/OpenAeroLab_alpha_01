# Read only sealed scores. No scoring, model fitting or interpolation in this display.
include("files.jl")
using JSON3,Printf
const reports=Dict{String,Any}()
const cases_h=Dict{String,Any}()
const pairlist=Any[]
@assert length(ARGS) in (2,4)
for (name,expected) in zip(ARGS[1:2:end],ARGS[2:2:end])
    verifyhl(name,expected)
    reports[name]=JSON3.read(read(here(name,"details.json")),Dict{String,Any})
    merge!(cases_h,reports[name]["rows"])
    append!(pairlist,reports[name]["comparisons"])
end
const finalview=haskey(reports,"report_combined")
@assert finalview ? length(reports)==1 && length(cases_h) in (39,40) : length(cases_h)==38
const outfile=finalview ? here("Drag_review.html") : here("../../TEMP_DELETEABLE/HL1_preview.html")
const chartscale=max(35,5ceil(Int,maximum(abs(s[k]) for c in values(cases_h) for s in values(c["scores"]) for k in ("pct","matched") if !isnothing(s[k]))/5))
const col=Dict("screen"=>"#006655","review"=>"#ac4308","unresolved"=>"#6e536e","excluded"=>"#5e6572")
const panelnames=["s05m15"=>"Sharp · 5% · M 0.15","s05m0"=>"Sharp · 5% · M 0","snatm15"=>"Sharp · natural · M 0.15",
    "f05m15"=>"Finite edge · 5% · M 0.15","s01m0"=>"Sharp · 1% · M 0","s01m15"=>"Sharp · 1% · M 0.15"]
const sections=[
    "Current CFD · 14°"=>["lab"=>"Lab mesh","dense"=>"Refined mesh"],
    "Archived CFD · original inlet"=>["original$a"=>"$(a)°" for a in angles],
    "Archived CFD · lower inlet turbulence"=>["lower$a"=>"$(a)°" for a in angles],
    "Independent historical grid study · A2"=>["A2$l$a"=>"$(a)° · $desc" for a in (10,15) for (l,desc) in (("M","medium"),("F","fine"),("C","coarse¹"))],
    ["XFOIL · "*name=>[id*"_$a"=>"$(a)°" for a in angles] for (id,name) in panelnames]...]
fmt(x)=isnothing(x) ? "—" : @sprintf("%+.2f%%",x)
clfmt(x)=isnothing(x) ? "—" : @sprintf("%+.4f",x)
function plot(s)
    function pos(x)
        @sprintf("%.3f",50+50*x/chartscale)
    end
    b=pos(-10)
    r=pos(10)
    marks=String[]
    for (i,key) in enumerate(("pct","matched"))
        m=s[key]
        isnothing(m) && continue
        x=pos(m)
        shape=i==1 ? "<circle cx='$x%' cy='10' r='4.4' fill='#1760a2'/>" :
                   "<rect x='$x%' y='18' width='8' height='8' transform='translate(-4 0)' fill='#952d61'/>"
        push!(marks,shape)
    end
    """<svg role="img" aria-label="Angle $(fmt(s["pct"])), equal lift $(fmt(s["matched"]))" width="100%" height="32">
    <rect x="$b%" width="$(1000/chartscale)%" height="32" fill="#d9efe8"/>
    <path d="M0 16H999" stroke="#dee4e5"/><line x1="50%" x2="50%" y1="0" y2="32" stroke="#53616d"/>
    <line x1="$b%" x2="$b%" y1="0" y2="32" stroke="#86c6b8"/><line x1="$r%" x2="$r%" y1="0" y2="32" stroke="#86c6b8"/>
    $(join(marks))</svg>"""
end
function condition(io,id,label,g)
    if !haskey(cases_h,id)
        println(io,"<tr><th>$label</th><td colspan='5' class='why'>No run in this record</td></tr>")
        return
    end
    row=cases_h[id]
    if !row["qualified"]
        flags=id=="dense" ? "Time limit reached · no drag comparison" : join(row["flags"],", ")
        println(io,"<tr><th>$label</th><td colspan='4' class='why'>$flags</td><td>Excluded</td></tr>")
        return
    end
    s=row["scores"][g]
    verdict=s["decision"]
    println(io,"""<tr><th>$label</th><td>$(clfmt(s["dcl"]))</td><td class="chart">$(plot(s))</td>
      <td class="angle">$(fmt(s["pct"]))</td><td class="load">$(fmt(s["matched"]))</td>
      <td style="color:$(col[verdict]);font-weight:700">$(uppercasefirst(verdict))</td></tr>""")
end
function gridtable(io,g)
    println(io,"""<div class="page" id="view$g"><h2>$g grit <small>$(g=="80" ? "Primary comparison" : "Surface preparation sensitivity")</small></h2>
    <p>Errors show calculation minus measurement. The shaded band spans ±10% drag. The centre line is exact agreement. Each row also needs a lift coefficient error within ±0.05 and a supported lift match.</p>
    <div class="scroll"><table><thead><tr><th>Case</th><th>ΔCL</th><th class="chart"><div class="axis"><span>−$(chartscale)%</span><span>0</span><span>+$(chartscale)%</span></div></th><th class="angle">● At angle</th><th class="load">■ Equal lift</th><th>Use</th></tr></thead>""")
    for (heading,items) in sections
        println(io,"<tbody><tr><th colspan='6' class='band'>$heading</th></tr>")
        for (id,label) in items
            condition(io,id,label,g)
        end
        println(io,"</tbody>")
    end
    println(io,"""</table></div><p>¹ Coarse A2 results retain a historical grid-spacing exception. Use the medium and fine levels for the primary refinement comparison. The 15° series uses the accepted Amendment 3 reruns. Each equal-lift value uses the measured drag at that row’s calculated lift, so the two rows in a pair can represent different loads.</p>
    <h2>Which changes matter?</h2>
    <p>Each row shows the change in calculated drag at fixed angle. A flag indicates a change of at least 2% in magnitude or a different screening outcome. The right-hand errors are differences in percentage points.</p>
    <div class="scroll"><table><thead><tr><th>Change</th><th>Angle</th><th>Δ drag</th><th>Δ error at angle</th><th>Δ error at lift</th><th>Flag</th></tr></thead><tbody>""")
    labels=Dict("current grid"=>"Lab → refined","inlet"=>"Original → lower inlet turbulence","A2 medium to fine"=>"A2 medium → fine",
        "A2 coarse context"=>"A2 coarse → fine¹","trip M0"=>"1% → 5% at M 0","trip M15"=>"1% → 5% at M 0.15","Mach early"=>"M 0 → 0.15 at 1%",
        "Mach 5pct"=>"M 0 → 0.15 at 5%","natural"=>"5% → natural at M 0.15","finite"=>"Sharp → finite at M 0.15 and 5%")
    pp(x)=isnothing(x) ? "—" : @sprintf("%+.2f pp",x)
    for pair in sort(pairlist;by=p->(p["group"]=="current grid" ? "" : p["group"],p["angle"]))
        label=labels[pair["group"]]
        a=Int(pair["angle"])
        if pair["qualified"]
            s=pair["scores"][g]
            flag=s["flag"] ? "Yes" : "No"
            println(io,"""<tr><th>$label</th><td>$(a)°</td><td>$(fmt(s["change"]))</td><td>$(pp(s["at_angle_pp"]))</td><td>$(pp(s["at_lift_pp"]))</td><td>$flag</td></tr>""")
        else
            println(io,"<tr><th>$label</th><td>$(a)°</td><td colspan='4' class='why'>No qualified pair</td></tr>")
        end
    end
    println(io,"</tbody></table></div></div>")
end
open(outfile,"w") do io
    print(io,"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
    <title>High-lift drag · Airfoil Lab</title>
    <style>
    *{box-sizing:border-box}body{margin:0 auto;max-width:1080px;padding:32px 4%;background:#f9faf9;color:#152941;font:16px/1.5 system-ui,sans-serif}
    header{border-top:5px solid #006655;padding-top:1rem}h1{font-size:clamp(30px,5vw,46px);line-height:1.1;margin:.3em 0;letter-spacing:-.03em}h2{font-size:23px;margin:1.3em 0 .25em}
    small{font-size:14px;color:#516278;font-weight:500}p{max-width:85ch;margin:.6em 0 1.1em}strong{color:#006655}
    input{position:absolute;opacity:0}label{cursor:pointer;display:inline-block;font-weight:650;font-size:15px;border:1px solid #b1c3cb;padding:7px 14px;border-radius:4px;background:white}
    input:checked+label{background:#124364;color:white;border-color:#124364}input:focus-visible+label{outline:3px solid #efb340}
    .page{display:none}#g80:checked~#view80,#g120:checked~#view120,#g180:checked~#view180{display:block}
    .scroll{overflow-x:auto;border:1px solid #ced8de;background:white}table{border-collapse:collapse;font-size:14px;font-variant-numeric:tabular-nums;width:100%;min-width:690px}
    th,td{padding:6px 12px;border-bottom:1px solid #e4e9ec;text-align:right}th:first-child,.band,.why{text-align:left}
    .band{background:#edf1f4;font-size:14px;color:#354b64;padding:10px 12px}.why{color:#626d79}
    .chart{width:32%;padding:0 12px}.axis{display:flex;justify-content:space-between;font-size:12px;color:#53616d}
    svg{display:block;overflow:hidden}.load{color:#952d61}.angle{color:#1760a2}a{color:#124364}
    footer{margin-top:30px;border-top:1px solid #c5d2d7;padding-top:18px}
    @media print{body{padding:0}input,label{display:none}tbody,tr{break-inside:avoid}*{print-color-adjust:exact}.scroll{overflow:visible}table{min-width:0;font-size:11px}}
    </style>
    <header><strong>OPENAEROLAB &nbsp; / &nbsp; 2D SECTIONS &nbsp; / &nbsp; HL1</strong><h1>High-lift drag</h1>
    <small>NACA 0012 · Reynolds number 6 million · 23 December 2026</small></header>
    <p><strong>14° check</strong> &nbsp; The current Lab grid predicted 12.81% too much drag at equal lift against the 80-grit curve. The refined calculation ran for two hours without converging. Its drag is excluded and the effect of this refinement remains unresolved.</p>
    <p>In the archived CFD runs, 10° cleared the drag screen for all three surface preparations. At 12° the answer depends on the grit. At 14° and 16° every measured curve shows excessive predicted drag. Use the controls to check individual conditions.</p>
    <p><b>Screen</b> supports shortlisting at this condition. <b>Review</b> means at least one error exceeds its limit. <b>Excluded</b> means the calculation failed an admission check and carries no accuracy claim. A transition warning means the lower surface transitioned later than requested.</p>""")
    for g in ("80","120","180")
        println(io,"""<input type="radio" name="grit" value="$g" id="g$g" $(g=="80" ? "checked" : "")><label for="g$g">$g grit</label>""")
    end
    for g in ("80","120","180")
        gridtable(io,g)
    end
    println(io,"""<footer><p>The wind tunnel used Mach 0.15 and transition strips. CFD uses incompressible, fully turbulent flow and a sharp trailing edge. XFOIL tests the sensitivity to Mach, geometry and transition settings. Its limits allow earlier natural transition. Excluded runs reported lower-face transition later than requested.</p>
    <p><a href="report_combined/conditions.csv">Force comparisons</a> · <a href="report_combined/sensitivity.csv">Paired changes</a> · <a href="report_combined/details.json">Run details</a> · <a href="READING.md">Study report</a> · <a href="https://ntrs.nasa.gov/citations/19880019495">NASA TM 4074</a></p></footer></html>""")
end
html=read(outfile,String)
@assert count("<table>",html)==count("</table>",html)==6
@assert count("<svg ",html)==3count(r->r["qualified"],values(cases_h))
@assert count("class=\"page\"",html)==3
println(length(cases_h)," cases · ",length(pairlist)," contrasts · ",chartscale,"% scale · ",digesthl(outfile))
