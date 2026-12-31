# Picture of one transonic validation job: surface pressure against the measured taps, Mach field, convergence.
#   julia --startup-file=no --project=<repo>/src plot_transonic.jl <results dir>   -> <results dir>/result.png
using Plots,TOML,Serialization,Printf,DelimitedFiles
const OUT=ARGS[1]
const REF=normpath(joinpath(@__DIR__,"..","..","..","..","01_PUBLIC_PROJECT_REPOSITORY","apps","airfoil_web","data","references"))
sm=TOML.parsefile(joinpath(OUT,"summary.toml"));case=sm["case"];cnd=sm["conditions"]
const SERIES=["#2a78d6","#eb6834","#1baf7a","#eda100","#e87ba4","#008300"]
const INK="#0b0b0b";const INK2="#52514e";const MUTED="#898781";const GRID="#e1e0d9";const SURF="#fcfcfb"
default(fontfamily="sans-serif",background_color=SURF,foreground_color_axis=MUTED,foreground_color_text=INK2,foreground_color_border=GRID,
    gridcolor=GRID,gridalpha=1,gridlinewidth=0.6,tickfontsize=8,guidefontsize=9,titlefontsize=10,legendfontsize=8,titlefontcolor=INK,
    guidefontcolor=INK2,framestyle=:axes,linewidth=2)

"Measured surface pressure of the case: vectors (x/c, Cp) and its source label, and reference forces if any."
function reference(case)
    if case=="case9"
        d=readdlm(joinpath(REF,"rae2822_case9_exp_full.csv"),',';comments=true,comment_char='#',skipstart=0)
        rows=[(Float64(d[k,2]),Float64(d[k,3])) for k in axes(d,1) if d[k,2] isa Number]
        return first.(rows),last.(rows),"experiment (Cook et al., AGARD AR-138)",(0.803,0.0168)
    elseif case=="case6"
        x=Float64[];cp=Float64[]
        for line in eachline(joinpath(REF,"rae2822_case6_cp.gen"))
            f=split(strip(line));length(f)==2||continue
            a=tryparse(Float64,f[1]);b=tryparse(Float64,f[2]);(a===nothing||b===nothing)&&continue
            push!(x,a);push!(cp,-b)                       # the file holds -Cp
        end
        return x,cp,"experiment (NASA NPARC file, Case 6)",nothing
    else
        alpha=cnd["alpha_deg"];x=Float64[];cp=Float64[];on=false
        for line in eachline(joinpath(REF,"onera_oat15a_cp.dat"))
            if startswith(strip(line),"ZONE");on=occursin(@sprintf("a = %.2f",alpha),line);continue;end
            on||continue
            f=split(strip(line));length(f)==2||continue
            a=tryparse(Float64,f[1]);b=tryparse(Float64,f[2]);(a===nothing||b===nothing)&&continue
            push!(x,a);push!(cp,b)
        end
        return x,cp,"experiment (ONERA S3Ch, DPW file)",nothing
    end
end
xr,cpr,reflabel,forces=reference(case)

# ---- surface pressure ----
d,h=readdlm(joinpath(OUT,"surface_cp.csv"),',';header=true)
xs=Float64.(d[:,1]);cps=Float64.(d[:,3]);up=d[:,4].=="upper"
p1=plot(xs[up],cps[up];color=SERIES[1],label="upper surface, computed",yflip=true,xlabel="x / c",ylabel="Cp (negative up)",
    legend=:bottomright,legend_background_color=SURF,legend_foreground_color=SURF,xlims=(-0.02,1.02),
    title=@sprintf("surface pressure: CL %.4f, CD %.5f",sm["final_CL"],sm["final_CD"])*(forces===nothing ? "" : @sprintf("  (measured %.3f, %.4f)",forces...)),titlelocation=:left)
plot!(p1,xs[.!up],cps[.!up];color=SERIES[2],label="lower surface, computed")
scatter!(p1,xr,cpr;color=SURF,markerstrokecolor=INK,markerstrokewidth=1.2,markersize=4,label=reflabel)

# ---- Mach field ----
nodes=deserialize(joinpath(OUT,"mesh_nodes.jls"));st=deserialize(joinpath(OUT,"final_state.jls"))
NI,NJ,NIW,NIF=nodes.NI,nodes.NJ,nodes.NIW,nodes.NIF;g=(size(st.fields["rho"],1)-NI)÷2
inner(a)=a[g+1:g+NI,g+1:g+NJ]
u=inner(st.fields["ux"]);v=inner(st.fields["uy"]);T=inner(st.fields["T"]);X=nodes.X;Y=nodes.Y
gam=1.4;cs2=sm["gas_cs2"];mach=@. hypot(u,v)/sqrt(gam*cs2*T)
x0,x1,y0,y1=-0.3,1.5,-0.45,0.75;nx=1200;ny=round(Int,nx*(y1-y0)/(x1-x0))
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
# The fill above is one value per cell, and a contour of that picture is a staircase. The field and the sonic line are
# therefore taken from the mesh of cell centres, split into triangles: linear inside each triangle, so the line is
# continuous and independent of the picture's pixels.
"Triangles (three linear cell indices each) of the cell-centre mesh, including the pairs facing each other across the wake cut."
function centre_triangles(NI,NJ,NIW)
    id(i,j)=(j-1)*NI+i;t=NTuple{3,Int}[]
    quad(a,b,c,d)=(push!(t,(a,b,c));push!(t,(a,c,d)))
    for j in 1:NJ-1,i in 1:NI-1;quad(id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1));end
    for i in 1:NIW-1;quad(id(i,1),id(i+1,1),id(NI-i,1),id(NI+1-i,1));end
    t
end
function fill_linear!(img,tris,xc,yc,m,x0,x1,y0,y1)
    ny,nx=size(img);dx=(x1-x0)/nx;dy=(y1-y0)/ny
    for (a,b,c) in tris
        ax,ay,bx,by,cx,cy=xc[a],yc[a],xc[b],yc[b],xc[c],yc[c]
        xl,xh=minimum((ax,bx,cx)),maximum((ax,bx,cx));yl,yh=minimum((ay,by,cy)),maximum((ay,by,cy))
        (xh<x0||xl>x1||yh<y0||yl>y1)&&continue
        d=(by-cy)*(ax-cx)+(cx-bx)*(ay-cy);abs(d)<1e-300&&continue
        for q in max(1,ceil(Int,(yl-y0)/dy+0.5)):min(ny,floor(Int,(yh-y0)/dy+0.5)),p in max(1,ceil(Int,(xl-x0)/dx+0.5)):min(nx,floor(Int,(xh-x0)/dx+0.5))
            xq=x0+(p-0.5)*dx;yq=y0+(q-0.5)*dy
            l1=((by-cy)*(xq-cx)+(cx-bx)*(yq-cy))/d;l2=((cy-ay)*(xq-cx)+(ax-cx)*(yq-cy))/d;l3=1-l1-l2
            (l1>=-1e-9&&l2>=-1e-9&&l3>=-1e-9)&&(img[q,p]=l1*m[a]+l2*m[b]+l3*m[c])
        end
    end
    img
end
"Level line of the triangle-wise linear field as joined polylines (x and y vectors, NaN between lines), inside the window."
function level_lines(tris,xc,yc,m,level,x0,x1,y0,y1)
    pts=Dict{Tuple{Int,Int},Tuple{Float64,Float64}}();links=Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}()
    for t in tris
        any(k->x0<=xc[k]<=x1&&y0<=yc[k]<=y1,t)||continue
        keys2=Tuple{Int,Int}[]
        for (a,b) in ((t[1],t[2]),(t[2],t[3]),(t[3],t[1]))
            (m[a]>=level)==(m[b]>=level)&&continue
            key=minmax(a,b);w=(level-m[a])/(m[b]-m[a])
            pts[key]=(xc[a]+w*(xc[b]-xc[a]),yc[a]+w*(yc[b]-yc[a]));push!(keys2,key)
        end
        length(keys2)==2||continue
        push!(get!(links,keys2[1],Tuple{Int,Int}[]),keys2[2]);push!(get!(links,keys2[2],Tuple{Int,Int}[]),keys2[1])
    end
    xs=Float64[];ys=Float64[];done=Set{Tuple{Int,Int}}()
    walk(start)=begin
        k=start
        while true
            push!(done,k);push!(xs,pts[k][1]);push!(ys,pts[k][2])
            nxt=findfirst(q->!(q in done),links[k]);nxt===nothing&&break;k=links[k][nxt]
        end
        if length(links[k])==2&&start in links[k]&&k!=start;push!(xs,pts[start][1]);push!(ys,pts[start][2]);end   # closed loop
        push!(xs,NaN);push!(ys,NaN)
    end
    for k in keys(links);length(links[k])==1&&!(k in done)&&walk(k);end      # open lines from their ends
    for k in keys(links);k in done||walk(k);end                              # closed loops
    xs,ys
end
xcc=vec([0.25*(X[i,j]+X[i+1,j]+X[i+1,j+1]+X[i,j+1]) for i in 1:NI,j in 1:NJ])
ycc=vec([0.25*(Y[i,j]+Y[i+1,j]+Y[i+1,j+1]+Y[i,j+1]) for i in 1:NI,j in 1:NJ])
machv=vec(mach)
# two-block (C+H) result: the strip's cells join the picture as a second set of triangles; the C block's two wake rows
# are then not neighbours, so no triangles span the cut
strip=hasproperty(nodes,:strip) ? nodes.strip : nothing
tris=centre_triangles(NI,NJ,strip===nothing ? NIW : 0)
if strip!==nothing
    Xh=permutedims(strip.X[:,end:-1:1]);Yh=permutedims(strip.Y[:,end:-1:1]);nsi,nsj=size(Xh).-1;fs=st.fields_strip
    cut(a)=a[g+1:g+nsi,g+1:g+nsj];mh=@. hypot($cut(fs["ux"]),$cut(fs["uy"]))/sqrt(gam*cs2*$cut(fs["T"]))
    off=length(xcc)
    append!(xcc,vec([0.25*(Xh[i,j]+Xh[i+1,j]+Xh[i+1,j+1]+Xh[i,j+1]) for i in 1:nsi,j in 1:nsj]))
    append!(ycc,vec([0.25*(Yh[i,j]+Yh[i+1,j]+Yh[i+1,j+1]+Yh[i,j+1]) for i in 1:nsi,j in 1:nsj]))
    append!(machv,vec(mh));append!(tris,[t.+off for t in centre_triangles(nsi,nsj,0)])
    for j in 1:nsj,i in 1:nsi            # one value per strip cell first, so that no pixel between the blocks stays empty
        qx=(Xh[i,j],Xh[i+1,j],Xh[i+1,j+1],Xh[i,j+1]);qy=(Yh[i,j],Yh[i+1,j],Yh[i+1,j+1],Yh[i,j+1])
        (maximum(qx)<x0||minimum(qx)>x1||maximum(qy)<y0||minimum(qy)>y1)&&continue
        for b in max(1,floor(Int,py(minimum(qy)))):min(ny,ceil(Int,py(maximum(qy)))),a in max(1,floor(Int,px(minimum(qx)))):min(nx,ceil(Int,px(maximum(qx))))
            inside(x0+(a-0.5)*(x1-x0)/nx,y0+(b-0.5)*(y1-y0)/ny,qx,qy)&&(img[b,a]=mh[i,j])
        end
    end
end
fill_linear!(img,tris,xcc,ycc,machv,x0,x1,y0,y1)
sx,sy=level_lines(tris,xcc,ycc,machv,1.0,x0,x1,y0,y1)
seq=cgrad(["#cde2fb","#86b6ef","#3987e5","#1c5cab","#0d366b"])
p2=heatmap(range(x0,x1;length=nx),range(y0,y1;length=ny),img;color=seq,aspect_ratio=:equal,xlims=(x0,x1),ylims=(y0,y1),
    colorbar_title="Mach number",xlabel="x / c",ylabel="y / c",title=@sprintf("Mach number field (maximum %.2f), sonic line in white",maximum(mach)),titlelocation=:left,grid=false)
plot!(p2,sx,sy;color=SURF,linewidth=1.2,label="")
w=NIW+1:NIW+NIF+1;plot!(p2,X[w,1],Y[w,1];color=INK,linewidth=1,label="")

# ---- convergence over the three levels ----
p3=plot(;yscale=:log10,xlabel="iteration (all mesh levels)",ylabel="residual / cold-start residual",legend=:topright,legend_columns=3,
    legend_background_color=SURF,legend_foreground_color=SURF,yticks=10.0 .^(-10:2:4),ylims=(1e-9,1e5),
    title=@sprintf("convergence: %d cells, %.0f s job on %d CPU threads",cnd["cells"],sm["job_total_seconds"],sm["threads"]),titlelocation=:left)
names6=["density","x-momentum","y-momentum","energy","k","omega"];off=0;series=[Float64[] for _ in 1:7]
for lv in sm["levels"]
    f=lv["coarsening"];hh=readdlm(joinpath(OUT,"history_L$f.csv"),',';skipstart=1);ref=lv["cold_reference_six"]
    isempty(series[1])||foreach(s->push!(s,NaN),series)
    append!(series[1],off.+hh[:,1]);for k in 1:6;append!(series[1+k],max.(hh[:,4+k]./ref[k],1e-12));end
    vline!(p3,[off];color=MUTED,linewidth=1,linestyle=:dash,label="")
    annotate!(p3,off+2,3e-9,text(f==1 ? "full mesh" : "1/$f mesh",7,:left,INK2))
    global off+=hh[end,1]
end
for k in 1:6;plot!(p3,series[1],series[1+k];color=SERIES[k],label=names6[k]);end
title=@sprintf("%s: M %.3f, alpha %.2f deg, Re %.3g, SST with trips at %.2f c. Implicit Newton solver, %s mesh %d x %d. Development result, not validated.",
    sm["label"],cnd["Mach"],cnd["alpha_deg"],cnd["Re"],cnd["trip"],sm["settings"]["mesh"]=="regular" ? "marched" : "app",cnd["NI"],cnd["NJ"])
haskey(cnd,"strip_NI")&&(title=replace(title,". Development result"=>@sprintf(" + strip %d x %d. Development result",cnd["strip_NI"],cnd["strip_NJ"]));title=replace(title,"Implicit Newton solver, marched mesh"=>"Two-block implicit Newton, marched C+H mesh"))
plot(p1,p2,p3;layout=@layout([a{0.42w} [b;c]]),size=(1500,820),left_margin=6Plots.mm,bottom_margin=5Plots.mm,dpi=140,plot_title=title,plot_titlefontsize=length(title)>170 ? 9 : 10)
savefig(joinpath(OUT,"result.png"));println("wrote ",joinpath(OUT,"result.png"))
