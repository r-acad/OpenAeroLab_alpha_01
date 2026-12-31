# read.jl [set]: the scan's shapes in the low-speed solver against the model (rule in STUDY_LOG.md): lift, lowest pressure and where, margin to the limit, the model's lowest pressure at the same angle and lift, drag
cd(@__DIR__);include("scan.jl")
z(s)=vec(readdlm(s=="a30" ? "results/d_030.z" : s=="a50t" ? "results/d_050_thickness_x_085.z" : "results/$s.z"))
for s in (isempty(ARGS) ? ["a30","a50t"] : ARGS),k in 1:6;f="results/$(s)_p$k.txt";isfile(f) || continue;x,y=section(z(s),k);b=basis(x,y)
    for l in eachline(f);m=match(r"^CASE alpha\s+(\S+) Re \S+ ncrit \S+(?: \S+/\S+)?\s+(\S+)\s+\d+ steps\s+\S+ s\s+CL (\S+) CD (\S+)",l);m===nothing && continue;d="results/$(s)_p$k"
        q=filter(q->startswith(q,"surface") && abs(parse(Float64,split(q,'_')[2])-parse(Float64,m[1]))<.0051,readdir(d))[1];a=parse(Float64,split(q,'_')[2]);T,h=readdlm("$d/$q",',';header=true);c(n)=Float64.(T[:,findfirst(==(n),vec(h))]);X,Y,cp=c("x"),c("y"),c("Cp");i=argmin(X)
        sum(Y[1:i])/i<sum(Y[i:end])/(length(X)-i+1) && (reverse!(X);reverse!(Y);reverse!(cp));L=lows(X,Y,cp);cl=parse(Float64,m[3]);C=CAL[k];P=lows(x,y,1 .-speed(b,a,cl).^2)+C.off;j=argmin(L);cm=C.lam*cli(b,a)-C.loss;need=(argmin(X);minimum(L)+SIG0[k])
        w(j)=(j>NW÷2 ? "lower " : "upper ")*string(EDGE[(j-1)%(NW÷2)+1]);@printf("%-5s p%d angle %+.3f %-10s lift %.4f (model %.4f, %+.1f %%; required %.2f) lowest %.4f in %s, margin %+.4f | model at this lift %.4f in %s, difference %+.4f | drag %s\n",s,k,a,m[2],cl,cm,100(cl/cm-1),CL0[k],L[j],w(j),need,minimum(P),w(argmin(P)),L[j]-minimum(P),m[4]);end;end
