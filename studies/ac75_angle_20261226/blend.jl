# blend.jl: scan2.jl's cases between two solved shapes, started from blends of them (a50t's correction): thickness between 0.85 and 1, lifts between 0.93 and 1
const FR=(.2,.35,.5,.65,.8);append!(empty!(ARGS),["a50t","none"]);include("scan2.jl")
rz(n)=vec(readdlm("results/s2_a50t_$n.z"));const HI=rz("d_050");const TH=rz("d_050_thickness_x_085")
cases=Any[(@sprintf("d 0.50 thickness x %.3f",f),(;d=.5,thickf=f),HI,TH) for f in (.86,.88,.9,.92,.95)]
push!(cases,("d 0.40 thickness x 0.950",(;d=.4,thickf=.95),HI,TH),("d 0.40 thickness x 0.925",(;d=.4,thickf=.925),HI,TH),("d 0.50 lifts x 0.940",(;d=.5,cl=fill(.94,6)),HI,rz("d_050_lifts_x_093")))
out=Vector{String}(undef,length(cases));Threads.@threads :dynamic for i in eachindex(cases);n,q,a,b=cases[i];r=nothing
    for w in FR;v=try best(;q...,start=(1-w).*a.+w.*b,iters=30) catch;continue end;(r===nothing || v.t<r.t) && (r=v);end
    out[i]=line(n,r);writedlm("results/s2_a50t_"*replace(n,' '=>'_',"."=>"")*".z",r.z);println(out[i]);flush(stdout);end
open(io->foreach(l->println(io,l),out),"results/blend_a50t.txt","w")
