# Convergence picture of a pressure-based cold job on the job clock (outside the job clock itself).
# Usage: julia --project=<repo>/src plot_pb.jl <results dir>   -> <results dir>/convergence.png
using Plots,TOML,Printf,DelimitedFiles
const OUT=ARGS[1]
sm=TOML.parsefile(joinpath(OUT,"summary.toml"))
const SERIES=["#2a78d6","#eb6834","#1baf7a"];const INK="#0b0b0b";const INK2="#52514e";const MUTED="#898781";const GRID="#e1e0d9";const SURF="#fcfcfb"
default(fontfamily="sans-serif",background_color=SURF,foreground_color_axis=MUTED,foreground_color_text=INK2,
    foreground_color_border=GRID,gridcolor=GRID,gridalpha=1,gridlinewidth=0.6,tickfontsize=8,guidefontsize=9,
    titlefontsize=10,legendfontsize=8,titlefontcolor=INK,guidefontcolor=INK2,framestyle=:axes,linewidth=2)
phase(prefix)=first(v for (k,v) in sm["phases"] if startswith(k,prefix))
starts=(phase("level 0 case ready"),phase("level 1 case ready"))
cells=(sm["conditions"]["cells_L0"],sm["conditions"]["cells_L1"])
t=Float64[];mom=Float64[];rk=Float64[];rw=Float64[];cl=Float64[];cd=Float64[]
for (l,s0) in zip(("L0","L1"),starts)
    d,h=readdlm(joinpath(OUT,"history_$l.csv"),',';header=true);h=vec(h);col(n)=Float64.(d[:,findfirst(==(n),h)])
    w=col("wall");for i in 2:length(w);w[i]<w[i-1]&&(w[i:end].+=w[i-1]);end   # a second march call (the closing steps) restarts its clock
    isempty(t)||foreach(a->push!(a,NaN),(t,mom,rk,rw,cl,cd))    # no line across the change of mesh
    append!(t,s0.+w);append!(mom,col("steady"));append!(rk,col("sk"));append!(rw,col("sw"));append!(cl,col("CL"));append!(cd,col("CD"))
end
total=sm["job_total_seconds"];xl=(0,total+4);CL=sm["CL"];CD=sm["CD"]
marks!(p,ytext)=(for (s0,n,name) in zip(starts,cells,("coarse mesh","full mesh"))
        vline!(p,[s0];color=MUTED,linewidth=1,linestyle=:dash,label="")
        ytext===nothing||annotate!(p,s0+2,ytext,text("$name\n$n cells",8,:left,:top,INK2))
    end;p)
p1=plot(;yscale=:log10,ylabel="steady residual",legend=:topright,legend_background_color=SURF,legend_foreground_color=SURF,
    yticks=10.0 .^(-8:2:2),ylims=(1e-7,1e3),xlims=xl,
    title=@sprintf("NACA 2412 (finite trailing edge), incompressible, Re 3e6, alpha %g deg, SST, %d cells, GPU: cold start to fields in %.0f s",sm["conditions"]["alpha_deg"],cells[2],total))
plot!(p1,t,mom./mom[1];color=SERIES[1],label="momentum / its first value")
plot!(p1,t,rk;color=SERIES[2],label="k (relative)")
plot!(p1,t,rw;color=SERIES[3],label="omega (relative)")
marks!(p1,4e2)
annotate!(p1,3,4e2,text("start-up: Julia, meshes,
GPU, compilation",8,:left,:top,INK2))
p2=plot(t,cl;color=SERIES[1],legend=false,ylabel="CL",ylims=(CL-0.03,CL+0.03),xlims=xl,title=@sprintf("lift coefficient, final %.5f",CL),titlelocation=:left)
marks!(p2,nothing)
p3=plot(t,cd;color=SERIES[2],legend=false,ylabel="CD",xlabel="job time from launch [s]",ylims=(CD-0.002,CD+0.002),xlims=xl,
    title=@sprintf("drag coefficient, final %.6f",CD),titlelocation=:left)
marks!(p3,nothing)
plot(p1,p2,p3;layout=grid(3,1,heights=[0.44,0.28,0.28]),size=(1300,900),left_margin=8Plots.mm,bottom_margin=4Plots.mm,dpi=140)
savefig(joinpath(OUT,"convergence.png"));println("wrote ",joinpath(OUT,"convergence.png"))
