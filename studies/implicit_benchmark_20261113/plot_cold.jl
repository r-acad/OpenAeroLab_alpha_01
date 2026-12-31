# Post-processing pictures of a cold job (outside the job clock): convergence history and solution.
# Usage: julia --project=<repo>/src plot_cold.jl <results dir>
using Plots,TOML,Serialization,Printf,DelimitedFiles
const OUT=ARGS[1]
sm=TOML.parsefile(joinpath(OUT,"summary.toml"))
# Palette roles (light surface): fixed categorical order, recessive chrome.
const SERIES=["#2a78d6","#eb6834","#1baf7a","#eda100","#e87ba4","#008300"]
const INK="#0b0b0b";const INK2="#52514e";const MUTED="#898781";const GRID="#e1e0d9";const SURF="#fcfcfb"
default(fontfamily="sans-serif",background_color=SURF,foreground_color_axis=MUTED,foreground_color_text=INK2,
    foreground_color_border=GRID,gridcolor=GRID,gridalpha=1,gridlinewidth=0.6,tickfontsize=8,guidefontsize=9,
    titlefontsize=10,legendfontsize=8,titlefontcolor=INK,guidefontcolor=INK2,framestyle=:axes,linewidth=2)

# ---- convergence history on the job clock ----
t0=sm["launcher_to_entry_seconds"]+sm["imports_includes_seconds"]+sm["fresh_mesh_seconds"]
rows=Any[];bounds=Tuple{Float64,String}[]
for lv in sm["levels"]
    f=lv["coarsening"];h=readdlm(joinpath(OUT,"history_L$f.csv"),',';skipstart=1)
    start=t0+lv["setup_seconds"];ref=lv["cold_reference_six"]
    push!(bounds,(t0,(f==1 ? "full mesh" : "1/$f mesh")*"\n$(lv["cells"]) cells"))
    for r in eachrow(h);push!(rows,(start+r[2],[r[4+k]/ref[k] for k in 1:6],r[14],r[15],f));end
    global t0+=lv["seconds"]
end
tt=first.(rows);names6=["density","x-momentum","y-momentum","energy","k","omega"]
xl=(0,sm["job_total_seconds"]+5)
p1=plot(;yscale=:log10,ylabel="residual / cold-start residual",legend=:topright,legend_columns=3,legend_background_color=SURF,
    legend_foreground_color=SURF,yticks=10.0 .^(-10:2:4),ylims=(1e-11,1e5),xlims=xl,
    title=@sprintf("NACA 2412, M 0.3, Re 3e6, alpha 4 deg, %d cells, CPU only: cold start to fields in %.0f s",sm["conditions"]["cells"],sm["job_total_seconds"]))
for k in 1:6;plot!(p1,tt,[max(r[2][k],1e-12) for r in rows];color=SERIES[k],label=names6[k]);end
p2=plot(tt,[r[3] for r in rows];color=SERIES[1],legend=false,ylabel="CL",ylims=(sm["final_CL"]-0.02,sm["final_CL"]+0.02),xlims=xl,
    title=@sprintf("lift coefficient, final %.5f",sm["final_CL"]),titlelocation=:left)
p3=plot(tt,[r[4] for r in rows];color=SERIES[2],legend=false,ylabel="CD",xlabel="job time from launch [s] (includes Julia start, compilation, mesh)",
    ylims=(sm["final_CD"]-0.002,sm["final_CD"]+0.004),xlims=xl,title=@sprintf("drag coefficient, final %.6f",sm["final_CD"]),titlelocation=:left)
for p in (p1,p2,p3),(tb,_) in bounds;vline!(p,[tb];color=MUTED,linewidth=1,linestyle=:dash,label="");end
for (tb,lab) in bounds;annotate!(p1,tb+2,3e-10,text(lab,7,:left,INK2));end
plot(p1,p2,p3;layout=grid(3,1,heights=[0.5,0.25,0.25]),size=(1100,900),left_margin=6Plots.mm,bottom_margin=3Plots.mm,dpi=150)
savefig(joinpath(OUT,"convergence.png"))

# ---- solution: surface pressure and Mach field ----
nodes=deserialize(joinpath(OUT,"mesh_nodes.jls"));st=deserialize(joinpath(OUT,"final_state.jls"))
NI,NJ,NIW,NIF=nodes.NI,nodes.NJ,nodes.NIW,nodes.NIF;g=(size(st.fields["rho"],1)-NI)÷2
inner(a)=a[g+1:g+NI,g+1:g+NJ]
rho=inner(st.fields["rho"]);u=inner(st.fields["ux"]);v=inner(st.fields["uy"]);T=inner(st.fields["T"])
X=nodes.X;Y=nodes.Y
xc=[(X[i,j]+X[i+1,j]+X[i,j+1]+X[i+1,j+1])/4 for i in 1:NI,j in 1:NJ]
yc=[(Y[i,j]+Y[i+1,j]+Y[i,j+1]+Y[i+1,j+1])/4 for i in 1:NI,j in 1:NJ]
gam=1.4;cs2=get(sm,"gas_cs2",2/3);Minf=sm["conditions"]["Mach"]
# freestream thermodynamic state from the outer boundary cell with the smallest x (upstream)
iup=argmin(xc[:,NJ]);pinf=rho[iup,NJ]*T[iup,NJ]
cp=[(rho[i,1]*T[i,1]/pinf-1)*2/(gam*Minf^2) for i in NIW+1:NIW+NIF]
xs=[(X[i,1]+X[i+1,1])/2 for i in NIW+1:NIW+NIF];ys=[(Y[i,1]+Y[i+1,1])/2 for i in NIW+1:NIW+NIF]
ile=argmin(xs);lower=1:ile;upper=ile:length(xs)
q1=plot(xs[upper],cp[upper];color=SERIES[1],label="upper surface",yflip=true,xlabel="x / c",ylabel="Cp (negative up)",
    legend=:topright,legend_background_color=SURF,legend_foreground_color=SURF,
    title=@sprintf("surface pressure, CL %.4f  CD %.5f",sm["final_CL"],sm["final_CD"]),titlelocation=:left)
plot!(q1,xs[lower],cp[lower];color=SERIES[2],label="lower surface")
mach=@. hypot(u,v)/sqrt(gam*cs2*T)
# Rasterise the curvilinear cells onto a pixel grid (each pixel takes the value of the cell containing its centre).
x0,x1,y0,y1=-0.35,1.6,-0.5,0.55;nx=1300;ny=round(Int,nx*(y1-y0)/(x1-x0))
img=fill(NaN,ny,nx);px(x)=(x-x0)/(x1-x0)*nx+0.5;py(y)=(y-y0)/(y1-y0)*ny+0.5
inside(xq,yq,qx,qy)=(s=0;for k in 1:4;l=k%4+1;c=(qx[l]-qx[k])*(yq-qy[k])-(qy[l]-qy[k])*(xq-qx[k]);c==0&&continue;sg=c>0 ? 1 : -1;s==0&&(s=sg);s!=sg&&return false;end;true)
for j in 1:NJ,i in 1:NI
    qx=(X[i,j],X[i+1,j],X[i+1,j+1],X[i,j+1]);qy=(Y[i,j],Y[i+1,j],Y[i+1,j+1],Y[i,j+1])
    (maximum(qx)<x0||minimum(qx)>x1||maximum(qy)<y0||minimum(qy)>y1)&&continue
    for b in max(1,floor(Int,py(minimum(qy)))):min(ny,ceil(Int,py(maximum(qy)))),a in max(1,floor(Int,px(minimum(qx)))):min(nx,ceil(Int,px(maximum(qx))))
        xq=x0+(a-0.5)*(x1-x0)/nx;yq=y0+(b-0.5)*(y1-y0)/ny
        inside(xq,yq,qx,qy)&&(img[b,a]=mach[i,j])
    end
end
seq=cgrad(["#cde2fb","#86b6ef","#3987e5","#1c5cab","#0d366b"])
q2=heatmap(range(x0,x1;length=nx),range(y0,y1;length=ny),img;color=seq,aspect_ratio=:equal,
    xlims=(x0,x1),ylims=(y0,y1),colorbar_title="Mach number",xlabel="x / c",ylabel="y / c",
    title="Mach number field",titlelocation=:left,grid=false)
plot!(q2,xs,ys;color=INK,linewidth=1,label="")
plot(q1,q2;layout=grid(1,2,widths=[0.42,0.58]),size=(1400,560),left_margin=6Plots.mm,bottom_margin=6Plots.mm,dpi=150)
savefig(joinpath(OUT,"solution.png"))
println("wrote ",joinpath(OUT,"convergence.png")," and solution.png")
