# Mesh regularity: numbers and pictures of the app's current mesh and of the marched mesh (mesh_regular.jl) for one case.
#   julia --startup-file=no --project=<repo>/src mesh_inspect.jl <case> <out dir> [modes...]
# modes: app_nested (the app's :aplus_nested_refined, fine resolution, collar on, no shock layer), app_none
# (one generator call, no refinement), regular (mesh_regular.jl; C+H with a strip block for a blunt trailing edge),
# app_ch (the app's own C+H mesh, read from <out dir>/app_ch.jls written by app_ch_mesh_export.jl).
# Writes <mode>.jls (nodes), metrics.toml, mesh_<mode>.png.
using Printf,Serialization,Statistics,TOML,Plots
const LBM_F=Float32
const HERE=@__DIR__
const REPO=normpath(joinpath(HERE,"..","..","..","..","01_PUBLIC_PROJECT_REPOSITORY"))
include(joinpath(REPO,"src","cmesh","cmesh_gen.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_metrics.jl"))
include(joinpath(REPO,"apps","airfoil_web","src","mesh","transonic_mesh.jl"))
include(joinpath(HERE,"mesh_regular.jl"))
const CASES=Dict("case9"=>(foil="rae2822_agard.dat",re=6.5e6,alpha=2.79,trip=0.03),"case6"=>(foil="rae2822_agard.dat",re=6.5e6,alpha=2.31,trip=0.03),
    "oat15a_2.5"=>(foil="onera_oat15a.dat",re=3.0e6,alpha=2.5,trip=0.07))
C=CASES[ARGS[1]];OUT=ARGS[2];mkpath(OUT);modes=length(ARGS)>2 ? ARGS[3:end] : ["app_nested","regular"]
af=CMeshGen.read_airfoil_dat(joinpath(REPO,"apps","airfoil_web","data","references",C.foil))
dn1=.7/(C.re*sqrt((.026*C.re^(-1/7))/2))
# MESH_WAKE_ASPECT: aspect-ratio cap of the marched mesh's first wake rows (default 200; off = wall spacing to the outlet)
const WAKE_ASPECT=(v=get(ENV,"MESH_WAKE_ASPECT","200");v=="off" ? nothing : parse(Float64,v))

function build(mode)
    base=(;dn1,alpha_deg=C.alpha,trip_upper=C.trip,trip_lower=C.trip,farfield_angle_deg=C.alpha)
    m=mode=="app_nested" ? _build_transonic_mesh(af;base...,n_foil=384,n_wake=96,n_normal=144,n_base=4,mesh_refinement=:aplus_nested_refined,normal_collar=true,shock_layer=false).mesh :
      mode=="app_none" ? _build_transonic_mesh(af;base...,n_foil=384,n_wake=64,n_normal=112,n_base=4,mesh_refinement=:none,normal_collar=false,shock_layer=false).mesh :
      mode=="regular" ? regular_transonic_mesh(af;n_foil=1152,n_wake=192,n_normal=128,dn1,alpha_deg=C.alpha,te_ds=1e-3,wake_aspect=WAKE_ASPECT).mesh :
      mode=="app_ch" ? deserialize(joinpath(OUT,"app_ch.jls")) : error("mode $mode")
    st=hasproperty(m,:strip) ? m.strip : nothing
    (X=Matrix(m.X),Y=Matrix(m.Y),NI=m.NI,NJ=m.NJ,NIW=m.NIW,NIF=m.NIF,strip=st===nothing ? nothing : (X=Matrix(st.X),Y=Matrix(st.Y),NI=st.NI,NJ=st.NJ))
end

pct(v,p)=isempty(v) ? NaN : sort(v)[clamp(ceil(Int,p*length(v)),1,length(v))]
"Regularity numbers of a structured mesh. `near` restricts to cells whose centre lies within 1.5 chords of mid-chord."
function regularity(m)
    X,Y,NI,NJ=m.X,m.Y,m.NI,m.NJ
    hi=[0.5*(hypot(X[i+1,j]-X[i,j],Y[i+1,j]-Y[i,j])+hypot(X[i+1,j+1]-X[i,j+1],Y[i+1,j+1]-Y[i,j+1])) for i in 1:NI,j in 1:NJ]
    hj=[0.5*(hypot(X[i,j+1]-X[i,j],Y[i,j+1]-Y[i,j])+hypot(X[i+1,j+1]-X[i+1,j],Y[i+1,j+1]-Y[i+1,j])) for i in 1:NI,j in 1:NJ]
    xc=[(X[i,j]+X[i+1,j]+X[i,j+1]+X[i+1,j+1])/4 for i in 1:NI,j in 1:NJ];yc=[(Y[i,j]+Y[i+1,j]+Y[i,j+1]+Y[i+1,j+1])/4 for i in 1:NI,j in 1:NJ]
    near=[hypot(xc[i,j]-0.5,yc[i,j])<1.5 for i in 1:NI,j in 1:NJ]
    rat(a,b)=max(a/b,b/a)
    ri=Float64[];rj=Float64[];rin=Float64[];rjn=Float64[]
    for j in 1:NJ,i in 1:NI-1;r=rat(hi[i+1,j],hi[i,j]);push!(ri,r);near[i,j]&&push!(rin,r);end
    for j in 1:NJ-1,i in 1:NI;r=rat(hj[i,j+1],hj[i,j]);push!(rj,r);near[i,j]&&push!(rjn,r);end
    # change of the wall-normal growth ratio between neighbouring COLUMNS (0 when all columns share one law)
    dg=Float64[]
    for j in 1:NJ-1,i in 1:NI-1;near[i,j]&&push!(dg,abs(log(hj[i,j+1]/hj[i,j])-log(hj[i+1,j+1]/hj[i+1,j])));end
    ang(ax,ay,bx,by)=acosd(clamp((ax*bx+ay*by)/(hypot(ax,ay)*hypot(bx,by)),-1,1))
    kj=Float64[];ki=Float64[]          # kinks of the wall-normal lines and of the layer lines (rows 2 and above)
    for i in 1:NI+1,j in 2:NJ
        hypot(X[i,j]-0.5,Y[i,j])<1.5&&push!(kj,ang(X[i,j]-X[i,j-1],Y[i,j]-Y[i,j-1],X[i,j+1]-X[i,j],Y[i,j+1]-Y[i,j]))
    end
    for j in 2:NJ+1,i in 2:NI
        hypot(X[i,j]-0.5,Y[i,j])<1.5&&push!(ki,ang(X[i,j]-X[i-1,j],Y[i,j]-Y[i-1,j],X[i+1,j]-X[i,j],Y[i+1,j]-Y[i,j]))
    end
    # kink of a line relative to its neighbours: second difference of the turning angle along the other index
    kjj=Float64[]
    for i in 2:NI,j in 3:NJ-1
        hypot(X[i,j]-0.5,Y[i,j])<1.5||continue
        t(ii)=atan(Y[ii,j+1]-Y[ii,j-1],X[ii,j+1]-X[ii,j-1])
        d=t(i+1)-2t(i)+t(i-1);d=abs(rad2deg(atan(sin(d),cos(d))));push!(kjj,d)
    end
    orth=Float64[];orthw=Float64[]
    for j in 1:NJ,i in 1:NI
        near[i,j]||continue
        ax=(X[i+1,j]+X[i+1,j+1]-X[i,j]-X[i,j+1]);ay=(Y[i+1,j]+Y[i+1,j+1]-Y[i,j]-Y[i,j+1])
        bx=(X[i,j+1]+X[i+1,j+1]-X[i,j]-X[i+1,j]);by=(Y[i,j+1]+Y[i+1,j+1]-Y[i,j]-Y[i+1,j])
        o=abs(90-ang(ax,ay,bx,by));push!(orth,o);j<=12&&m.NIW<i<=m.NIW+m.NIF&&push!(orthw,o)
    end
    vol=[0.5*((X[i+1,j+1]-X[i,j])*(Y[i,j+1]-Y[i+1,j])-(X[i,j+1]-X[i+1,j])*(Y[i+1,j+1]-Y[i,j])) for i in 1:NI,j in 1:NJ]
    Dict("cells"=>NI*NJ,"NI"=>NI,"NJ"=>NJ,"area_min"=>minimum(vol),
        "tangential_ratio_max"=>maximum(ri),"tangential_ratio_near_p999"=>pct(rin,.999),"tangential_ratio_near_max"=>maximum(rin),
        "normal_ratio_max"=>maximum(rj),"normal_ratio_near_p999"=>pct(rjn,.999),"normal_ratio_near_max"=>maximum(rjn),
        "growth_change_between_columns_p99"=>pct(dg,.99),"growth_change_between_columns_max"=>maximum(dg),
        "normal_line_kink_deg_p999"=>pct(kj,.999),"normal_line_kink_deg_max"=>maximum(kj),
        "normal_line_direction_jump_deg_p999"=>pct(kjj,.999),"normal_line_direction_jump_deg_max"=>maximum(kjj),
        "layer_line_kink_deg_p999"=>pct(ki,.999),"layer_line_kink_deg_max"=>maximum(ki),
        "nonorthogonality_deg_near_mean"=>mean(orth),"nonorthogonality_deg_near_p99"=>pct(orth,.99),"nonorthogonality_deg_near_max"=>maximum(orth),
        "nonorthogonality_deg_wall12_max"=>maximum(orthw),"cell_height_at_y0.1c_over_shock"=>hj[m.NIW+round(Int,0.78m.NIF),findfirst(j->yc[m.NIW+round(Int,0.78m.NIF),j]-yc[m.NIW+round(Int,0.78m.NIF),1]>0.1,1:NJ)])
end

"Numbers of the strip block (blunt trailing edge) and of its two interfaces with the C block, within 1.5 chords."
function strip_regularity(m)
    s=m.strip;X,Y,NI,NJ=s.X,s.Y,s.NI,s.NJ
    ang(ax,ay,bx,by)=acosd(clamp((ax*bx+ay*by)/(hypot(ax,ay)*hypot(bx,by)),-1,1))
    orth=Float64[];ar=Float64[]
    for j in 1:NJ,i in 1:NI
        hypot((X[i,j]+X[i+1,j+1])/2-0.5,(Y[i,j]+Y[i+1,j+1])/2)<1.5||continue
        ax=(X[i+1,j]+X[i+1,j+1]-X[i,j]-X[i,j+1])/2;ay=(Y[i+1,j]+Y[i+1,j+1]-Y[i,j]-Y[i,j+1])/2
        bx=(X[i,j+1]+X[i+1,j+1]-X[i,j]-X[i+1,j])/2;by=(Y[i,j+1]+Y[i+1,j+1]-Y[i,j]-Y[i+1,j])/2
        push!(orth,abs(90-ang(ax,ay,bx,by)));push!(ar,max(hypot(ax,ay)/hypot(bx,by),hypot(bx,by)/hypot(ax,ay)))
    end
    # cell height across each leg: the C block's first row against the strip's edge cell, at every station
    jump=Float64[];rat(a,b)=max(a/b,b/a)
    for k in 1:NI+1
        hypot(X[k,1]-0.5,Y[k,1])<1.5||continue
        il=m.NIW+2-k;iu=m.NIW+m.NIF+k
        push!(jump,rat(hypot(X[k,2]-X[k,1],Y[k,2]-Y[k,1]),hypot(m.X[il,2]-m.X[il,1],m.Y[il,2]-m.Y[il,1])))
        push!(jump,rat(hypot(X[k,NJ+1]-X[k,NJ],Y[k,NJ+1]-Y[k,NJ]),hypot(m.X[iu,2]-m.X[iu,1],m.Y[iu,2]-m.Y[iu,1])))
    end
    h=[hypot(X[1,j+1]-X[1,j],Y[1,j+1]-Y[1,j]) for j in 1:NJ]
    wall=hypot(m.X[m.NIW+2,2]-m.X[m.NIW+2,1],m.Y[m.NIW+2,2]-m.Y[m.NIW+2,1])
    Dict("strip_cells"=>NI*NJ,"strip_cross_cells"=>NJ,"strip_nonorthogonality_deg_near_max"=>maximum(orth),
        "strip_aspect_ratio_near_max"=>maximum(ar),"interface_height_ratio_near_max"=>maximum(jump),
        "interface_height_ratio_at_corner"=>jump[1],"strip_cross_ratio_at_base_max"=>maximum(rat(h[j+1],h[j]) for j in 1:NJ-1),
        "base_edge_cell_over_wall_cell"=>h[1]/wall,"total_cells"=>NI*NJ+m.NI*m.NJ)
end

const INK="#0b0b0b";const MUTED="#898781";const SURF="#fcfcfb";const LINE="#2a78d6";const LINE2="#eb6834"
default(fontfamily="sans-serif",background_color=SURF,foreground_color_axis=MUTED,foreground_color_text="#52514e",foreground_color_border="#e1e0d9",
    tickfontsize=7,titlefontsize=9,titlefontcolor=INK,grid=false,legend=false,framestyle=:box)
"Grid lines of one block inside a window (NaN between lines). `ei`, `ej`: draw every ei-th column and ej-th row."
function block_lines(X,Y,box,ei,ej)
    x0,x1,y0,y1=box;xs=Float64[];ys=Float64[]
    inb(i,j)=x0-0.3(x1-x0)<=X[i,j]<=x1+0.3(x1-x0)&&y0-0.3(y1-y0)<=Y[i,j]<=y1+0.3(y1-y0)
    for j in 1:ej:size(X,2)
        for i in 1:size(X,1);inb(i,j) ? (push!(xs,X[i,j]);push!(ys,Y[i,j])) : (push!(xs,NaN);push!(ys,NaN));end
        push!(xs,NaN);push!(ys,NaN)
    end
    for i in 1:ei:size(X,1)
        for j in 1:size(X,2);inb(i,j) ? (push!(xs,X[i,j]);push!(ys,Y[i,j])) : (push!(xs,NaN);push!(ys,NaN));end
        push!(xs,NaN);push!(ys,NaN)
    end
    xs,ys
end
# `every` thins both families in the overview window; the strip block (blunt edge) is drawn in the second colour
function panel(m,box,title;every=1)
    x0,x1,y0,y1=box
    xs,ys=block_lines(m.X,m.Y,box,every,every)
    p=plot(xs,ys;color=LINE,linewidth=0.35,aspect_ratio=:equal,xlims=(x0,x1),ylims=(y0,y1),title=title,titlelocation=:left)
    if m.strip!==nothing
        xs,ys=block_lines(m.strip.X,m.strip.Y,box,every,every);plot!(p,xs,ys;color=LINE2,linewidth=0.35)
        plot!(p,m.strip.X[1,:],m.strip.Y[1,:];color=INK,linewidth=1.2)
    end
    w=m.NIW+1:m.NIW+m.NIF+1;plot!(p,m.X[w,1],m.Y[w,1];color=INK,linewidth=1.2)
    p
end
const BLUNT=startswith(ARGS[1],"oat15a")
const BOXES=BLUNT ? [((-0.6,1.9,-1.0,1.0),"near field (every 4th line)",4),((-0.03,0.09,-0.05,0.05),"nose",1),((0.93,1.09,-0.065,0.065),"trailing edge",1),
        ((0.99,1.04,-0.02,0.02),"base and strip block (orange)",1),((0.9988,1.0038,0.0005,0.0045),"upper base corner",1)] :
    [((-0.6,1.9,-1.0,1.0),"near field (every 4th line)",4),((-0.03,0.09,-0.05,0.05),"nose",1),((0.93,1.09,-0.065,0.065),"trailing edge",1),((0.35,0.85,0.0,0.4),"upper surface, shock region",1)]
metrics=Dict{String,Any}();rows=Any[]
nb=length(BOXES)
# the overview window thins the lines; a mesh with many more columns than the marched one is thinned further there
thin(m,b)=b[3]==1 ? (1,1) : (b[3]*max(1,round(Int,m.NI/1536)),b[3])
function panels(m,title1)
    map(BOXES) do b
        ei,ej=thin(m,b);t=b===BOXES[1] ? title1*b[2] : b[2]
        x0,x1,y0,y1=b[1];xs,ys=block_lines(m.X,m.Y,b[1],ei,ej)
        q=plot(xs,ys;color=LINE,linewidth=0.35,aspect_ratio=:equal,xlims=(x0,x1),ylims=(y0,y1),title=t,titlelocation=:left)
        if m.strip!==nothing
            xs,ys=block_lines(m.strip.X,m.strip.Y,b[1],ei,ej);plot!(q,xs,ys;color=LINE2,linewidth=0.35)
            plot!(q,m.strip.X[1,:],m.strip.Y[1,:];color=INK,linewidth=1.2)
        end
        w=m.NIW+1:m.NIW+m.NIF+1;plot!(q,m.X[w,1],m.Y[w,1];color=INK,linewidth=1.2)
        q
    end
end
cells(m)=m.NI*m.NJ+(m.strip===nothing ? 0 : m.strip.NI*m.strip.NJ)
dims(m)=m.strip===nothing ? @sprintf("%d x %d",m.NI,m.NJ) : @sprintf("%d x %d + strip %d x %d",m.NI,m.NJ,m.strip.NI,m.strip.NJ)
for mode in modes
    t=@elapsed m=try build(mode) catch e;println(mode,": mesh generation failed: ",first(sprint(showerror,e),300));nothing end
    m===nothing&&continue
    mode=="app_ch"||serialize(joinpath(OUT,mode*".jls"),m)
    r=regularity(m);r["generation_seconds"]=mode=="app_ch" ? deserialize(joinpath(OUT,"app_ch.jls")).generation_seconds : t
    m.strip===nothing||merge!(r,strip_regularity(m));metrics[mode]=r
    @printf("%s: %s = %d cells in %.1f s\n",mode,dims(m),cells(m),r["generation_seconds"])
    for k in sort(collect(keys(r)));@printf("   %-44s %s\n",k,string(round(r[k];sigdigits=4)));end
    push!(rows,(mode,m,r))
    plot(panels(m,"")...;layout=(1,nb),size=(500nb,560),dpi=130,plot_title="$(ARGS[1]) mesh: $mode, $(dims(m)) cells",plot_titlefontsize=10,left_margin=3Plots.mm)
    savefig(joinpath(OUT,"mesh_$mode.png"))
end
open(io->TOML.print(io,metrics;sorted=true),joinpath(OUT,"metrics.toml"),"w")
# before/after picture: one row per mesh, the same windows
if length(rows)>=2
    name(mode)=mode=="regular" ? "new marched mesh" : mode=="app_ch" ? "app C+H mesh" : "app mesh (nested refinement)"
    short(mode)=mode=="regular" ? "new" : "app"
    ps=Any[]
    for (mode,m,r) in rows;append!(ps,panels(m,@sprintf("%s, %s
",name(mode),dims(m))));end
    plot(ps...;layout=(length(rows),nb),size=(500nb,560*length(rows)),dpi=110,left_margin=3Plots.mm,
        plot_title=(BLUNT ? "ONERA OAT15A (blunt trailing edge), C block in blue, strip block in orange" : "RAE 2822 mesh regularity")*
            ", same windows. Mean / 99th percentile non-orthogonality within 1.5 chords: "*
            join([@sprintf("%s %.1f / %.0f deg",short(mode),r["nonorthogonality_deg_near_mean"],r["nonorthogonality_deg_near_p99"]) for (mode,m,r) in rows],", ")*
            "; kink of wall-normal lines: "*join([@sprintf("%s %.1f deg",short(mode),r["normal_line_kink_deg_max"]) for (mode,m,r) in rows],", ")*
            "; cells: "*join([@sprintf("%s %d",short(mode),cells(m)) for (mode,m,r) in rows],", "),plot_titlefontsize=10)
    savefig(joinpath(OUT,"mesh_before_after.png"))
end
