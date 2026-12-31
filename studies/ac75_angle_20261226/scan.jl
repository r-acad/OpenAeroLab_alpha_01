# scan.jl <group>: the smallest possible excess of suction over the limit, over all shapes of the family and all flap angles, when every point must stand +-d degrees at its required lift
#   t(d) = min over shape and flaps of  max over points k, angles a(lift) + {-d, 0, d} and the wall of  (-sigma*_k + 0.001 - lowest Cp).   t <= 0: possible.
# Shape: ac75g plus 6 + 6 smooth functions (class function times Bernstein polynomials of degree 5), thickness at 0.1, 0.3, 0.5, 0.7, 0.9 at least `thick` times the present one,
# nose radius at least 0.004484, flaps within 8 deg. Sequential linear programmes with a trust region. Pressures and lifts from model.jl; no drag in it.
include("model.jl");include(joinpath(@__DIR__,"../../tools/qp_ipm.jl"));using LinearAlgebra
z0=vcat(zeros(NM),FLAP0);SGN[]=1.
const CAL=let z=vcat(zeros(NM),FLAP0);map(1:6) do k;x,y=section(z,k);b=basis(x,y);S=stored(k);a=[s[1] for s in S];c=[s[2] for s in S];lam,loss=hcat([cli(b,v) for v in a],-ones(length(a)))\c;m=argmin(abs.(c.-CL0[k]));(lam=lam,loss=loss,off=S[m][3]-lows(x,y,1 .-speed(b,a[m],c[m]).^2),a=a[m]);end;end
const ST=(.1,.3,.5,.7,.9); thick(x,y)=(s=sides(x,y);[lin(s[1]...,q)-lin(s[2]...,q) for q in ST])
function radius(x,y);l=argmin(x);r=Inf;for i in l-6:l+6;a=(x[i-1],y[i-1]);b=(x[i],y[i]);c=(x[i+1],y[i+1]);A=abs((b[1]-a[1])*(c[2]-a[2])-(c[1]-a[1])*(b[2]-a[2]))/2;r=min(r,hypot(b[1]-a[1],b[2]-a[2])*hypot(c[1]-b[1],c[2]-b[2])*hypot(c[1]-a[1],c[2]-a[2])/4A);end;r;end
function lowsat(z,k,d,cl);x,y=section(z,k);b=basis(x,y);q=CAL[k];need=(cl+q.loss)/q.lam;G=hypot(b.g0,b.g9);a=asind(need/2G)-atand(b.g0,b.g9);  # cli = 2 (g0 cos a + g9 sin a)
    a,reduce(hcat,[lows(x,y,1 .-speed(b,a+e,q.lam*cli(b,a+e)-q.loss).^2)+q.off for e in (d==0 ? (0.,) : (0.,-d,d))]);end
function best(;d,thickf=1.,cl=ones(6),sig=ones(6),pts=1:6,start=vcat(zeros(NM),FLAP0),iters=60,rmin=.004484)
    n=NM+6;z=copy(start);T0=thickf.*thick(X0,Y0);TG=reduce(hcat,[thick(X0,Y0.+SC.*MODES[j])-thick(X0,Y0) for j in 1:NM]);ev(z)=[lowsat(z,k,d,cl[k]*CL0[k])[2] for k in 1:6];lim=-SIG0.*sig.+.001
    merit(z,L)=(o=outline(z);maximum(maximum(lim[k].-L[k]) for k in pts)+20*max(0,maximum(T0-thick(o...)))+20*max(0,rmin-radius(o...)))
    L=ev(z);t=merit(z,L);box=1.;hist=Float64[t]
    for it in 1:iters
        J=[zeros(length(L[k]),n) for k in 1:6];for k in pts,j in vcat(1:NM,NM+k);y=copy(z);h=j<=NM ? .05 : .02;y[j]+=h;y2=copy(z);y2[j]-=h;J[k][:,j]=vec(lowsat(y,k,d,cl[k]*CL0[k])[2]-lowsat(y2,k,d,cl[k]*CL0[k])[2])/2h;end
        o=outline(z);r0=radius(o...);rg=[(y=copy(z);y[j]+=.05;(radius(outline(y)...)-r0)/.05) for j in 1:NM];rows=Vector{Float64}[];rhs=Float64[]
        for k in pts,i in eachindex(L[k]);L[k][i]>0 && continue;push!(rows,vcat(-J[k][i,:],-1.));push!(rhs,L[k][i]-lim[k]);end
        th=thick(o...);for s in eachindex(ST);push!(rows,vcat(-TG[s,:],zeros(7)));push!(rhs,th[s]-T0[s]);end;push!(rows,vcat(-rg,zeros(7)));push!(rhs,r0-rmin)
        for k in 1:6;e=zeros(n+1);e[NM+k]=1;push!(rows,e);push!(rhs,8-z[NM+k]);push!(rows,-e);push!(rhs,8+z[NM+k]);end
        took=false;for _ in 1:7;H=Matrix(1e-6I,n+1,n+1);g=zeros(n+1);g[end]=1;B=vcat(reduce(vcat,permutedims.(rows)),Matrix(1.0I,n,n+1),-Matrix(1.0I,n,n+1))
            y,_=qp_ipm(H,g,B,vcat(rhs,fill(box,2n)));zn=z+y[1:n];Ln=ev(zn);tn=merit(zn,Ln)
            if tn<t-1e-6;gain=(t-tn)/max(t-y[end],1e-9);z,L,t=zn,Ln,tn;gain>.6 && (box=min(2box,6.));gain<.25 && (box/=2);took=true;break;end;box/=3;box<1e-3 && break;end
        push!(hist,t);took || break;it>8 && hist[end-6]-t<2e-5 && break
    end;(;t,z,L,it=length(hist)-1);end
function line(name,r;pts=1:6);o=outline(r.z);a=argmax([maximum((-SIG0[k]+.001).-r.L[k]) for k in pts]);@sprintf("%-34s t %+.4f  steps %2d  flaps %s  thickness %s radius %.4f  excess by point %s",name,r.t,r.it,join([@sprintf("%+.1f",v) for v in r.z[NM+1:end]]," "),join([@sprintf("%.4f",v) for v in thick(o...)]," "),radius(o...),join([@sprintf("%+.4f",maximum((-SIG0[k]+.001).-r.L[k])) for k in 1:6]," "));end
if abspath(PROGRAM_FILE)==@__FILE__
    G=ARGS[1];cases=G=="d" ? [(@sprintf("d %.2f",d),(;d)) for d in (0.,.05,.1,.15,.2,.3,.4,.5)] :
        G=="thick" ? [(@sprintf("d %.2f thickness x %.2f",d,f),(;d,thickf=f)) for d in (.2,.5) for f in (.6,.7,.8,.9,1.1,1.2)] :
        G=="one" ? [(@sprintf("d 0.50 point %d alone",k),(;d=.5,pts=k:k)) for k in 1:6] : error("group?")
    out=Vector{String}(undef,length(cases));Threads.@threads :dynamic for i in eachindex(cases);n,q=cases[i];s=@elapsed r=best(;q...);out[i]=line(n,r)*@sprintf("  %.0f s",s);writedlm(joinpath(@__DIR__,"results/"*replace(n,' '=>'_',"."=>"")*".z"),r.z);println(out[i]);flush(stdout);end
    open(joinpath(@__DIR__,"results/scan_$G.txt"),"w") do io;foreach(l->println(io,l),out);end
end
