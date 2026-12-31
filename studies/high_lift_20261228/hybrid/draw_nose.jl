# draw_nose.jl <out.png> : the control of a NACA 2412 (hinge 0.75) turned by 20 degrees, close-up of the hinge: arc = :xfoil (before) and arc = :tangent (since 29 Dec 2026), with the turning of the outline at each end of the arc
# JXfoil of the worktree cp1 (branch hinge-spacing) is loaded from its folder; run with a project that has CairoMakie
using CairoMakie,Printf
pushfirst!(LOAD_PATH,joinpath(@__DIR__,"..","..","..","TEMP_DELETEABLE","cp1","third_party","JXfoil"));using JXfoil
@assert occursin("cp1",pathof(JXfoil))
a=naca4_airfoil(2412;n=801);q=flap_nose(a,.75);H=q.hinge;b=(.66,.86,-.035,.075);fig=Figure(backgroundcolor=:white,fontsize=26)
bend(f)=[atand((f.x[k]-f.x[k-1])*(f.y[k+1]-f.y[k])-(f.y[k]-f.y[k-1])*(f.x[k+1]-f.x[k]),(f.x[k]-f.x[k-1])*(f.x[k+1]-f.x[k])+(f.y[k]-f.y[k-1])*(f.y[k+1]-f.y[k])) for k in 2:length(f.x)-1]
Label(fig[0,1:2],"NACA 2412, control turned 20 degrees about a hinge at 0.75 of the chord";fontsize=30,color="#222222",halign=:left)
for (c,(arc,name)) in enumerate(((:xfoil,"Before: the arc was not tangent to the surfaces"),(:tangent,@sprintf("Now: round nose about the hinge, radius %.2f %% of the chord",100q.upper_radius))))
    f=deflect_flap(a,.75,20.;arc,narc=48,merge=.1);ax=Axis(fig[1,c];aspect=DataAspect(),limits=(b...,),title=name,titlefont=:regular,titlealign=:left,width=800,height=round(Int,800*(b[4]-b[3])/(b[2]-b[1])));hidedecorations!(ax)
    poly!(ax,Point2f.(f.x,f.y);color="#dfe7f0",strokecolor="#1d3a5f",strokewidth=3)
    yh=arc==:xfoil ? flap_hinge(a,.75;arc=:xfoil)[2] : H[2];r=arc==:xfoil ? maximum(f.y[k] for k in 1:length(f.x) if abs(f.x[k]-.75)<1e-3)-yh : q.upper_radius
    t=range(0,2pi;length=200);lines!(ax,.75 .+r.*cos.(t),yh .+r.*sin.(t);color="#d9580d",linestyle=:dash,linewidth=2.5);scatter!(ax,[.75],[yh];color="#d9580d",markersize=16);text!(ax,.7535,yh;text="hinge",color="#333333",align=(:left,:center),fontsize=24)
    B=bend(f);S=[k for k in eachindex(B) if abs(f.x[k+1]-.75)<.1 && abs(B[k])>1.5]
    for k in S;x,y=f.x[k+1],f.y[k+1];up=y>yh;scatter!(ax,[x],[y];color=:white,strokecolor="#8e1b12",strokewidth=3,markersize=18);text!(ax,x+(up ? (x<.755 ? -.004 : .004) : -.004),y+(up ? .006 : -.006);text=@sprintf("corner %.0f°",abs(B[k])),color="#333333",align=(up && x>.755 ? :left : :right,up ? :bottom : :top),fontsize=24);@printf("%s corner %.2f at %.4f %.4f\n",arc,B[k],x,y);end
end
resize_to_layout!(fig);save(ARGS[1],fig;px_per_unit=1.2)
