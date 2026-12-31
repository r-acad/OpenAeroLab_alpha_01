# cp_stations.jl <surface csv> ... : pressure coefficient above and below at a few stations of the main element (share of the nested chord) and of the flap (share of its own chord), and the lowest value of each
using DelimitedFiles,Printf
for f in ARGS
    d,h=readdlm(f,',';header=true);h=strip.(vec(String.(h)));d=d[d[:,findfirst(==("tag"),h)].==1,:];c(n)=Float64.(d[:,findfirst(==(n),h)]);x=c("x");y=c("y");cp=c("Cp")
    e=ones(Int,length(x));for i in 2:length(x);e[i]=e[i-1]+(hypot(x[i]-x[i-1],y[i]-y[i-1])>0.05);end;println(basename(f))
    for k in 1:e[end]
        q=findall(==(k),e);X=x[q];Y=y[q];C=cp[q];z=argmax(X);a=argmax([hypot(X[i]-X[z],Y[i]-Y[z]) for i in eachindex(X)]);L=hypot(X[z]-X[a],Y[z]-Y[a]);t=((X[z]-X[a])/L,(Y[z]-Y[a])/L);s=[((X[i]-X[a])*t[1]+(Y[i]-Y[a])*t[2])/L for i in eachindex(X)]
        lo=extrema((z,a));A=lo[1]:lo[2];B=vcat(lo[2]:length(X),1:lo[1]);up=sum(Y[A])/length(A)>sum(Y[B])/length(B) ? collect(A) : collect(B);S=k==1 ? (0.30,0.50,0.60,0.70,0.80,0.90,0.94) : (0.1,0.2,0.35,0.5,0.7,0.85,0.95);sc=k==1 ? L : 1.
        at(v)=(p=sort(up,by=i->s[i]);j=clamp(searchsortedlast([s[i]*sc for i in p],v),1,length(p)-1);u=p[j];w=p[j+1];C[u]+(C[w]-C[u])*(v-s[u]*sc)/((s[w]-s[u])*sc))
        print(k==1 ? "  main " : "  flap ");for v in S;@printf(" %.2f: %5.2f ",v,at(v));end;@printf("  lowest %.2f\n",minimum(C))
    end
end
