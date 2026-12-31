# sweep_strip.jl <repo> <out.png> <title> <foil.dat> <note> <angles, comma> <name 1>=<label 1> <name 2>=<label 2>: how the separated flow grows with the angle, one column per model, from the fields that sweep_m.jl keeps.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil sweep_strip.jl ...
using CairoMakie,Printf,Serialization
let s=replace(read(joinpath(@__DIR__,"..","steady_solver","plot_fields.jl"),String),"\r\n"=>"\n");a=first(findfirst("const INK",s));b=first(findfirst("struct Run",s));include_string(Main,s[a:b-1]);end
const FIELDS=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","sweep_fields"))
const BK=cgrad(["#b5430c","#f08a4b","#ffffff","#cfe3f8","#6aa8e6","#1757ac"],[0.,.18,.25,.45,.7,1.])          # zero at a quarter of -0.5 to 1.5
const AL=parse.(Float64,split(ARGS[6],','));const COLS=[split(q,'=';limit=2) for q in ARGS[7:end]]
const FOIL=[(parse(Float64,q[1]),parse(Float64,q[2])) for q in (split(l) for l in eachline(ARGS[4])) if length(q)==2 && tryparse(Float64,q[1])!==nothing && abs(parse(Float64,q[1]))<=1.5]
function field(name,al)
    global NI,NJ;f=joinpath(FIELDS,@sprintf("%s_%05.2f.jls",name,al));isfile(f) || return nothing;d=deserialize(f);ni,nj=maximum(d.ci),maximum(d.cj);ni*nj==length(d.x) || error("$f: not one block")
    M(v)=(A=fill(NaN,ni,nj);for c in eachindex(v);A[d.ci[c],d.cj[c]]=v[c];end;A);NI,NJ=ni-1,nj-1;s,c=sincosd(d.alpha);x,y,u,v=M(d.x),M(d.y),M(d.u),M(d.v)
    (;x=x.*c.+y.*s,y=y.*c.-x.*s,u=u.*c.+v.*s,v=v.*c.-u.*s,foil=[Point2f(p*c+q*s,q*c-p*s) for (p,q) in FOIL],d.cl,d.cd)
end
seam!(A)=for p in axes(A,1),q in 2:size(A,2)-1;isnan(A[p,q]) && (A[p,q]=(A[p,q-1]+A[p,q+1])/2);end                  # the hair-line between the two sides of the wake
const W=(-.12,1.42,-.40,.20);const fig=Figure(size=(1040*length(COLS)+60,round(Int,1000*(W[4]-W[3])/(W[2]-W[1])+60)*length(AL)+260),backgroundcolor=:white)
Label(fig[0,1:length(COLS)],ARGS[3];fontsize=38,font=:bold,halign=:left,tellwidth=false)
for (r,al) in enumerate(AL),(c,(name,label)) in enumerate(COLS)
    d=field(name,al);d===nothing && (println("no field ",name," ",al);continue);a=Axis(fig[r,c];aspect=DataAspect(),title=@sprintf("%s, %g°: lift %.3f",label,al,d.cl),titlealign=:left,titlefont=:regular,titlesize=28)
    xs,ys,A=raster(d.x,d.y,(d.u,d.v),W,1000);foreach(seam!,A);heatmap!(a,xs,ys,A[1];colormap=BK,colorrange=(-.5,1.5),nan_color=:white)
    for y0 in range(W[3],W[4],length=20)[2:end-1];lines!(a,streamline(xs,ys,A[1],A[2],W[1]+.004,y0);color=(INK,.33),linewidth=1.2);end
    poly!(a,d.foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);limits!(a,W...);hidedecorations!(a);hidespines!(a)
end
Colorbar(fig[length(AL)+1,1:length(COLS)];vertical=false,colormap=BK,colorrange=(-.5,1.5),label="Speed along the stream over the free-stream speed (orange: the flow runs backwards)",width=Relative(.6),height=22,labelcolor=GREY,ticklabelcolor=GREY,labelsize=26,ticklabelsize=24)
Label(fig[length(AL)+2,1:length(COLS)],ARGS[5];fontsize=26,color=GREY,halign=:left,justification=:left,tellwidth=false);rowgap!(fig.layout,12);save(ARGS[2],fig;px_per_unit=1);println("saved ",ARGS[2])
