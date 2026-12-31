# mesh_probe.jl <repo> <private root> <input.toml> <section.dat> ...: today's low-speed C mesh around each section, on the processor; its worst cells and where they are. No flow.
ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH)
include(joinpath(ARGS[1],"apps","airfoil_web","src","lowspeed_native_loader.jl"));using TOML,Printf,KernelAbstractions,Serialization
const P=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030")).native;const C=TOML.parsefile(ARGS[3])
let s=read(joinpath(@__DIR__,"..","stall_correction_20261227","case_run.jl"),String);for l in split(s,'\n');(startswith(l,"const TOP=") || startswith(l,"const E=")) && include_string(Main,String(l));end;end
function probe(foil)
    e=merge(E,Dict("PB_FOIL"=>foil,"PB_ALPHA"=>"0","PB_RE"=>"3e6","PB_BACKEND"=>"cpu"),Dict{String,String}(String.(split(a,"=";limit=2))[1]=>String.(split(a,"=";limit=2))[2] for a in split(get(ENV,"XK",""),';') if a!=""));k,src=P.read_knobs(e);P.apply_speed_auto!(k,src)
    b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(b);m=P.build_faces(b)
    top(v,n)=partialsortperm(v,1:n;rev=true);th=m.theta;sk=hypot.(m.skx,m.sky)./hypot.(m.dx,m.dy)
    gr=[(a=m.vol[m.own[f]];c=m.vol[m.nei[f]];max(a,c)/min(a,c)) for f in 1:m.nf]
    println("   mesh hash ",first(b.hashes[1],12)," ",first(b.hashes[2],12));@printf("%s: %d cells, smallest %.2e; faces over 60 deg %d, over 70 %d, over 80 %d\n",basename(foil),m.nc,minimum(m.vol),count(>(60),th),count(>(70),th),count(>(80),th))
    for (n,v) in (("angle",th),("skew",sk),("growth",gr));f=top(v,3);println("   ",rpad(n,7),join([@sprintf("%.2f at (%.3f, %+.3f)",v[g],m.xf[g],m.yf[g]) for g in f],"  "));end
    w=b.NIW+1:b.NIW+b.NIF+1;x=b.X[w,1];y=b.Y[w,1];d=hypot.(diff(x),diff(y));h=[q for q in eachindex(d) if 0.70<=x[q]<=0.80]
    rt=[max(d[q],d[q+1])/min(d[q],d[q+1]) for q in 1:length(d)-1];@printf("   nose spacing %.6f %.6f, largest ratio of neighbours %.3f at x %.3f\n",d[argmin(x)],d[argmin(x)-1],maximum(rt),x[argmax(rt)+1])
    @printf("   wall spacing between x 0.70 and 0.80: %.4f to %.4f\n",minimum(d[h]),maximum(d[h]));serialize(joinpath(@__DIR__,"results",basename(foil)*get(ENV,"TAG","")*".jls"),(;X=b.X,Y=b.Y,NIW=b.NIW,NIF=b.NIF))
end
mkpath(joinpath(@__DIR__,"results"));for f in ARGS[4:end];try;Base.invokelatest(probe,f);catch err;println(basename(f),": REFUSED: ",first(sprint(showerror,err),400));end;end
