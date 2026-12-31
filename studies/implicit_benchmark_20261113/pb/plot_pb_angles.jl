# Summary picture of several pressure-based cold jobs: CL, CD and job time against angle of attack.
# Usage: julia --project=<repo>/src plot_pb_angles.jl <out.png> <results dir> [<results dir> ...]
using Plots,TOML,Printf
out=ARGS[1];sms=[TOML.parsefile(joinpath(d,"summary.toml")) for d in ARGS[2:end]]
sort!(sms;by=s->s["conditions"]["alpha_deg"])
a=[s["conditions"]["alpha_deg"] for s in sms];cl=[s["CL"] for s in sms];cd=[s["CD"] for s in sms];t=[s["job_total_seconds"] for s in sms]
settled=[s["stop_L1"]=="loads" for s in sms]
const SERIES=["#2a78d6","#eb6834","#1baf7a"];const INK="#0b0b0b";const INK2="#52514e";const MUTED="#898781";const GRID="#e1e0d9";const SURF="#fcfcfb"
default(fontfamily="sans-serif",background_color=SURF,foreground_color_axis=MUTED,foreground_color_text=INK2,foreground_color_border=GRID,
    gridcolor=GRID,gridalpha=1,gridlinewidth=0.6,tickfontsize=9,guidefontsize=10,titlefontsize=11,titlefontcolor=INK,guidefontcolor=INK2,
    framestyle=:axes,linewidth=2,legend=false,markersize=7,markerstrokewidth=2,markerstrokecolor=SURF,xticks=a)
lab(p,x,y,s;dy)=annotate!(p,x,y+dy,text(s,9,:center,INK))
p1=plot(a,cl;color=SERIES[1],marker=:circle,xlabel="angle of attack [deg]",ylabel="CL",title="lift coefficient",titlelocation=:left,ylims=(0,1.75),xlims=(2.5,13.5))
for k in eachindex(a);lab(p1,a[k],cl[k],@sprintf("%.4f",cl[k]);dy=0.11);end
p2=plot(a,cd;color=SERIES[2],marker=:circle,xlabel="angle of attack [deg]",ylabel="CD",title="drag coefficient",titlelocation=:left,ylims=(0,0.026),xlims=(2.5,13.5))
for k in eachindex(a);lab(p2,a[k],cd[k],@sprintf("%.5f",cd[k]);dy=0.0017);end
p3=bar(a,t;color=SERIES[3],linecolor=SURF,bar_width=1.6,xlabel="angle of attack [deg]",ylabel="seconds",
    title="job time, launch to fields (line: 300 s)",titlelocation=:left,ylims=(0,520),xlims=(2.5,13.5))
hline!(p3,[300];color=MUTED,linewidth=1,linestyle=:dash)
for k in eachindex(a);lab(p3,a[k],t[k],@sprintf("%.0f s",t[k])*(settled[k] ? "" : "\nloads not settled");dy=settled[k] ? 20 : 38);end
plot(p1,p2,p3;layout=(1,3),size=(1500,470),left_margin=7Plots.mm,bottom_margin=8Plots.mm,top_margin=3Plots.mm,dpi=150,
    plot_title="Pressure-based solver, NACA 2412 finite trailing edge, Re 3e6, SST, 175k cells, GPU: cold-start jobs with identical settings",plot_titlefontsize=11)
savefig(out);println("wrote ",out)
