# Progress pictures of 23 Dec 2026, from the result files of this study and of HL2 (coupled_controls).
#   julia --startup-file=no --project=<repo>/third_party/JXfoil plot_progress.jl <raw outputs folder> <tag Lab 14> <tag refined 14> <tag half-size 14> <tag Lab 14 in a fresh process>
using CairoMakie,TOML,Printf
const RAW,LAB,DENSE,HALF,COLD=ARGS;const V=normpath(joinpath(@__DIR__,".."));const S(t)=TOML.parsefile(joinpath(RAW,t,"summary.toml"))
const BLUE,ORANGE,INK,GREY="#257de0","#f47230","#191919","#666666"
set_theme!(fontsize=22,textcolor=INK,fonts=(regular="Segoe UI",bold="Segoe UI Bold"))
hist(f)=(r=split.(readlines(f)[2:end],',');(cumsum(parse.(Float64,getindex.(r,5))),parse.(Float64,getindex.(r,6))))
app(t)=TOML.parsefile(joinpath(V,"coupled_controls",t,"result.toml"))
old=[app("c_lab")["march_wall_seconds"],app("c_dense")["march_wall_seconds"],TOML.parsefile(joinpath(@__DIR__,"kept","ref_lab2_14","summary.toml"))["run_wall"]]
new=[S(LAB)["wall_with_levels"],S(DENSE)["wall_with_levels"],S(HALF)["wall_with_levels"]]
names=["Lab mesh, 73,728 cells\n(graphics card)","Refined mesh, 127,232 cells\n(graphics card)","Half-size mesh, 18,432 cells\n(8 processor threads)"]
for (a,b,n) in zip(old,new,names);@printf("%s: %.1f s -> %.1f s, %.1f times\n",replace(n,"\n"=>" "),a,b,a/b);end
let fig=Figure(size=(1500,1000),backgroundcolor=:white)
    Label(fig[0,1],"Same answer in 1 to 2 minutes instead of 21 to 65";fontsize=34,font=:bold,halign=:left,tellwidth=false)
    ax=Axis(fig[1,1];xlabel="Time to the converged answer at 14 degrees, minutes",yticks=([3,2,1],names),xgridcolor=(GREY,.18),ygridvisible=false,
        topspinevisible=false,rightspinevisible=false,leftspinevisible=false,yticksvisible=false,xlabelcolor=GREY,xticklabelcolor=GREY)
    for (k,y) in enumerate((3,2,1))
        barplot!(ax,[y+.19],[old[k]/60];direction=:x,width=.34,color=ORANGE);barplot!(ax,[y-.19],[new[k]/60];direction=:x,width=.34,color=BLUE)
        text!(ax,old[k]/60+.6,y+.19;text=@sprintf("%.0f min",old[k]/60),align=(:left,:center));text!(ax,new[k]/60+.6,y-.19;text=@sprintf("%.0f s",new[k])*(k==1 ? @sprintf("   (%.0f s right after a program start)",S(COLD)["wall_with_levels"]) : ""),align=(:left,:center),font=:bold)
    end
    xlims!(ax,0,76);ylims!(ax,.5,3.5)
    Legend(fig[2,1],[PolyElement(color=ORANGE),PolyElement(color=BLUE)],["Current method","New steady mode"];orientation=:horizontal,framevisible=false,halign=:left,tellwidth=false)
    Label(fig[3,1],"Lift and drag agree to seven digits. New times include the start on a coarser mesh. Code compilation after each program start\n(1 to 2.5 minutes on the graphics card) is left out of the new times and is part of the current method's graphics-card times.";fontsize=18,color=GREY,halign=:left,justification=:left,tellwidth=false)
    save(joinpath(@__DIR__,"figures","speed_20261223.png"),fig)
end
let fig=Figure(size=(1500,900),backgroundcolor=:white)
    a=hist(joinpath(V,"coupled_controls","c_lab","loads_history.csv"));b=hist(joinpath(RAW,LAB,"loads_history.csv"));k0=S(LAB)["levels"][1]["krylov"]
    Label(fig[0,1],"Both reach the same strict stop, the new mode with far less work";fontsize=34,font=:bold,halign=:left,tellwidth=false)
    ax=Axis(fig[1,1];xscale=log10,yscale=log10,xlabel="Linear-solver iterations so far",ylabel="Momentum residual of the steady equations",xgridcolor=(GREY,.18),ygridcolor=(GREY,.18),
        topspinevisible=false,rightspinevisible=false,xlabelcolor=GREY,ylabelcolor=GREY,xticklabelcolor=GREY,yticklabelcolor=GREY,xticks=([1e3,1e4,1e5,5e5],["1,000","10,000","100,000","500,000"]),
        yticks=([1e3,1,1e-3,1e-6],["1,000","1","0.001","0.000001"]))
    hlines!(ax,[1e-6];color=GREY,linestyle=:dash,linewidth=1.5);text!(ax,620,1.4e-6;text="required to stop",color=GREY,fontsize=18,align=(:left,:bottom))
    lines!(ax,a[1],a[2];color=ORANGE,linewidth=2.5);lines!(ax,k0.+b[1],b[2];color=BLUE,linewidth=2.5)
    text!(ax,1.3e5,3.;text=@sprintf("Current method\n%s iterations",replace(string(round(Int,a[1][end])),r"(?<=\d)(?=(\d{3})+$)"=>",")),align=(:left,:bottom))
    text!(ax,k0+b[1][end]*1.25,1e-5;text=@sprintf("New steady mode\n%s iterations, start\non the coarser mesh included",replace(string(round(Int,k0+b[1][end])),r"(?<=\d)(?=(\d{3})+$)"=>",")),align=(:left,:bottom))
    xlims!(ax,600,9e5);ylims!(ax,2e-7,1e4)
    Label(fig[2,1],"Lab mesh, 14 degrees. The new curve begins where the coarser mesh hands over.";fontsize=18,color=GREY,halign=:left,tellwidth=false)
    save(joinpath(@__DIR__,"figures","convergence_20261223.png"),fig)
end
let fig=Figure(size=(1500,850),backgroundcolor=:white),t=read(joinpath(V,"coupled_controls","readdense.out"),String),cd=app("c_dense")["cd"],lab=app("c_lab")["cd"]
    e=[parse(Float64,match(Regex("refined grit $g: .*?at equal lift ([0-9.]+) %"),t)[1]) for g in (80,120,180)];ex=cd./(1 .+e./100)
    Label(fig[0,1],"High-lift drag is still 20 to 27 % too high, and a finer mesh does not fix it";fontsize=32,font=:bold,halign=:left,tellwidth=false)
    n=["Calculated,\nrefined mesh","Calculated,\nLab mesh","Tunnel,\n80 grit","Tunnel,\n120 grit","Tunnel,\n180 grit"];v=[cd,lab,ex...].*1e4
    ax=Axis(fig[1,1];ylabel="Drag at 14 degrees, counts (0.0001)",xticks=(1:5,n),ygridcolor=(GREY,.18),xgridvisible=false,topspinevisible=false,rightspinevisible=false,ylabelcolor=GREY,yticklabelcolor=GREY)
    barplot!(ax,1:5,v;width=.55,color=[BLUE,BLUE,ORANGE,ORANGE,ORANGE]);text!(ax,1:5,v.+2;text=[@sprintf("%.0f",x) for x in v],align=(:center,:bottom),font=:bold)
    ylims!(ax,0,220);println("tunnel drag at the refined lift: ",ex," errors ",e)
    Label(fig[2,1],"NACA 0012, Reynolds number 6 million. Tunnel values are read at the refined calculation's lift.\nGrit is the roughness strip that trips the boundary layer.";fontsize=18,color=GREY,halign=:left,justification=:left,tellwidth=false)
    save(joinpath(@__DIR__,"figures","drag14_20261223.png"),fig)
end
