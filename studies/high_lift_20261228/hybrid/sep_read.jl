# sep_read.jl <surface csv> ... : where the wall friction along the chord of each element's upper side first turns backwards for three points running (share of the element's own chord, from its nose; 0.03 to 0.985) and how much of the upper side flows back.
# The file's tag 1 is the wall, 2 the blunt edge; the elements follow one another, so a new one starts where the position jumps by more than 0.05
using DelimitedFiles,Printf
for f in ARGS
    d,h=readdlm(f,',';header=true);h=strip.(vec(String.(h)));d=d[d[:,findfirst(==("tag"),h)].==1,:];c(n)=Float64.(d[:,findfirst(==(n),h)])
    x=c("x");y=c("y");fx=c("cfx");fy=c("cfy");e=ones(Int,length(x));for i in 2:length(x);e[i]=e[i-1]+(hypot(x[i]-x[i-1],y[i]-y[i-1])>0.05);end;print(rpad(replace(basename(f),".surface.csv"=>""),22))
    for k in 1:e[end]
        q=findall(==(k),e);X=x[q];Y=y[q];z=argmax(X);a=argmax([hypot(X[i]-X[z],Y[i]-Y[z]) for i in eachindex(X)]);L=hypot(X[z]-X[a],Y[z]-Y[a]);t=((X[z]-X[a])/L,(Y[z]-Y[a])/L);C=fx[q].*t[1].+fy[q].*t[2]
        s=[((X[i]-X[a])*t[1]+(Y[i]-Y[a])*t[2])/L for i in eachindex(X)];n=[-(X[i]-X[a])*t[2]+(Y[i]-Y[a])*t[1] for i in eachindex(X)]
        half=i->n[i]>sum(n[j] for j in eachindex(X) if abs(s[j]-s[i])<0.03)/count(j->abs(s[j]-s[i])<0.03,eachindex(X))
        u=sort([i for i in eachindex(X) if 0.03<s[i]<0.985 && half(i)];by=i->s[i]);j=findfirst(m->all(C[u[r]]<0 for r in m:min(m+2,length(u))),1:length(u))
        @printf("  element %d (%d of %d points above): %s, %4.1f %% flow back",k,length(u),length(q),j===nothing ? "attached      " : @sprintf("breaks at %.2f",s[u[j]]),100count(i->C[i]<0,u)/length(u))
    end;println()
end
