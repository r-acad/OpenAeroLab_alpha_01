# layer_pin2sub.jl : the cure for the transonic solver: its two held cells (6 nu/(beta1 d^2)) kept and the correction of layer.jl's way "sub" added in the cells above them. Reads layer.jl and adds the way "p2sub".
src=read(joinpath(@__DIR__,"layer.jl"),String)
src=replace(src,"pin=startswith(way,\"pinY\")"=>"pin=way==\"p2sub\" ? 2 : startswith(way,\"pinY\")","if startswith(way,\"sub\")"=>"if startswith(way,\"sub\") || way==\"p2sub\"","length(way)>3 && (sl["=>"startswith(way,\"sub\") && length(way)>3 && (sl[","if abspath(PROGRAM_FILE)==@__FILE__"=>"if false")
include_string(Main,src)
REF=solve(.02,1.02,"pin3");Y0=1000.;Uref=at(REF,Y0);ways=["pin2","p2sub","sub"]
println("change of friction in per cent; first cell's height in wall units");@printf("%-8s","h1+");foreach(w->@printf("%9s",w),ways);println()
for g in (1.05,1.12,1.2), h1 in (.1,.2,.4,.8,1.4,2.,2.8,4.)
    h1==.1 && println("growth ",g);@printf("%-8.2f",h1);for w in ways;r=solve(h1,g,w);@printf("%9.2f%s",100dcf(at(r,Y0),Uref),r.res<1e-7 ? " " : "!");end;println()
end
