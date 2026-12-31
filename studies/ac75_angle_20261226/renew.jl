# renew.jl: the lift law and the pressure corrections of the model, read again at the new shapes (a30, a50t) from their own runs, beside those of iteration 62. `recal(k)` lists them by shape.
include("scan.jl")
const SETS=[("g62",vcat(zeros(NM),FLAP0)),("a30",vec(readdlm("results/d_030.z"))),("a50t",vec(readdlm("results/d_050_thickness_x_085.z"))),("b50",vec(readdlm("results/s2_a50t_d_050_thickness_x_0880.z"))),("b35",vec(readdlm("results/s2_a50t_d_035.z"))),("c50",vec(readdlm("results/s3_a50t_d_050_thickness_x_085.z"))),("c25",vec(readdlm("results/s3_a50t_d_025.z")))]
function runs(s,k);s=="g62" && return [(q[1],q[2],q[3]) for q in stored(k)];f="results/$(s)_p$k.txt";A=Tuple{Float64,Float64,Vector{Float64}}[];isfile(f) || return A
    for l in eachline(f);m=match(r"^CASE alpha\s+(\S+) Re \S+ ncrit \S+(?: \S+/\S+)?\s+STEADY\s+\d+ steps\s+\S+ s\s+CL (\S+) CD",l);m===nothing && continue;d="results/$(s)_p$k"
        q=filter(q->startswith(q,"surface") && abs(parse(Float64,split(q,'_')[2])-parse(Float64,m[1]))<.0051,readdir(d))[1];T,h=readdlm("$d/$q",',';header=true);c(n)=Float64.(T[:,findfirst(==(n),vec(h))]);X,Y,cp=c("x"),c("y"),c("Cp");i=argmin(X)
        sum(Y[1:i])/i<sum(Y[i:end])/(length(X)-i+1) && (reverse!(X);reverse!(Y);reverse!(cp));push!(A,(parse(Float64,split(q,'_')[2]),parse(Float64,m[2]),lows(X,Y,cp)));end;sort!(A;by=first);end
# lift law with iteration 62's factor kept when there are fewer than three runs
function recal(s,z,k);S=runs(s,k);length(S)<3 && return nothing;x,y=section(z,k);b=basis(x,y);a=[q[1] for q in S];c=[q[2] for q in S];lam,loss=hcat([cli(b,v) for v in a],-ones(length(a)))\c;m=argmin(abs.(c.-CL0[k]))
    (lam=lam,loss=loss,off=S[m][3]-lows(x,y,1 .-speed(b,a[m],c[m]).^2),a=a[m],miss=maximum(abs.(hcat([cli(b,v) for v in a],-ones(length(a)))*[lam,loss].-c)));end
if abspath(PROGRAM_FILE)==@__FILE__
    for k in 1:6;for (s,z) in SETS;q=recal(s,z,k);q===nothing && continue
        o=outline(z);u,l=sides(section(z,k)...);cl=rad2deg(atan(lin(u...,.97)-lin(u...,.995),.025));@printf("p%d %-5s lift = %.4f x potential - %.4f (miss %.5f)  upper side closes at %.1f deg  lost at the required lift %.4f\n",k,s,q.lam,q.loss,q.miss,cl,(CL0[k]+q.loss)/q.lam-CL0[k])
        println("         upper ",join([@sprintf("%+.3f",v) for v in q.off[1:NW÷2]]," "),"\n         lower ",join([@sprintf("%+.3f",v) for v in q.off[NW÷2+1:end]]," "));end;end
end
