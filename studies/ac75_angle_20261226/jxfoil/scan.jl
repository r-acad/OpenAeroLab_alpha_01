# scan.jl <name> key=value ...: how large a change of angle can a section stand at the six operating points? (26 December 2026)
# JXfoil, incompressible, turbulent from 0.01 chord. Shape: the design ac75g (iteration 62) plus 6 + 6 smooth functions on the upper and
# lower side, and a flap angle per point (hinge 0.75, blend 0.09, at most 8 deg), as in the design tool. For a given change of angle d the
# programme lowers the largest violation t = max over points, over the angles a(lift) - d, a, a + d, and over the wall, of  -sigma* - Cp.
# t <= 0: every point stands +-d. Keys: d=0.5 iters=25 thick=1.0 (lower bound of the thickness at 0.1 ... 0.9, times the present one)
# cl=1.0 (factor on the lifts) sig=1.0 (factor on the limits) points=1,2,3,4,5,6 start=<file> box=1 panels=160
using JXfoil,Printf,LinearAlgebra,DelimitedFiles
include(joinpath(@__DIR__,"../../../tools/qp_ipm.jl"))
const kv=Dict(Pair(split(a,'=';limit=2)...) for a in ARGS[2:end]); key(k,d)=haskey(kv,k) ? parse(typeof(d),kv[k]) : d
const D=key("d",.5); const PTS=parse.(Int,split(get(kv,"points","1,2,3,4,5,6"),','))
const CL=key("cl",1.).*[.50,.26,.19,.37,.18,.13]; const SIG=key("sig",1.).*[.52,.38,.33,.44,.33,.32]; const RE=[3.5e6,5e6,6e6,4e6,6e6,8e6]
const XH=.75; const BL=.09; const NB=5; const NM=2(NB+1); const SC=2e-3; const SF=1.; const PANELS=key("panels",160)
ramp(x)=(s=clamp((x-XH+BL)/2BL,0,1);s^3*(10-15s+6s^2))                      # the design tool's flap: the rotation's displacement, blended (flapfield)
# the outline without a flap: point 1's section of iteration 62 with its +0.4094 deg taken out
function turn(x,y,deg,yh);X=similar(x);Y=similar(y);for i in eachindex(x);w=ramp(x[i]);s,c=sincosd(deg);X[i]=x[i]+w*(XH+(x[i]-XH)*c+(y[i]-yh)*s-x[i]);Y[i]=y[i]+w*(yh-(x[i]-XH)*s+(y[i]-yh)*c-y[i]);end;X,Y;end
lin(xs,ys,x)=(i=clamp(searchsortedlast(xs,x),1,length(xs)-1);ys[i]+(ys[i+1]-ys[i])*(x-xs[i])/(xs[i+1]-xs[i]))
sides(x,y)=(l=argmin(x);((x[l:-1:1],y[l:-1:1]),(x[l:end],y[l:end])))
mid(x,y)=(s=sides(x,y);(lin(s[1]...,XH)+lin(s[2]...,XH))/2)
const RAW=readdlm(joinpath(@__DIR__,"../../ac75_third_opinion/sections/g62/p1.dat");skipstart=1); const FLAP0=[.4094,-4.3710,-4.6949,-2.3833,-5.2275,-6.0757]
const X0,Y0=let x=Float64.(RAW[:,1]),y=Float64.(RAW[:,2]);y[1]<y[end] && (reverse!(x);reverse!(y));turn(x,y,-FLAP0[1],mid(x,y));end
bern(i,x)=binomial(NB,i)*x^i*(1-x)^(NB-i); mode(i,x)=(x=clamp(x,0,1);sqrt(x)*(1-x)*bern(i,x))
const IL=argmin(X0); const MODES=[[(j<=NB+1)==(k<=IL) ? mode((j-1)%(NB+1),X0[k]) : 0. for k in eachindex(X0)] for j in 1:NM]
outline(z)=(X0,Y0.+SC.*sum(z[j].*MODES[j] for j in 1:NM))
section(z,k)=(o=outline(z);t=turn(o[1],o[2],SF*z[NM+k],mid(o...));repanel_airfoil(Airfoil("s$k",t[1],t[2]);npan=PANELS))
const ST=(.1,.3,.5,.7,.9); thick(x,y)=(s=sides(x,y);[lin(s[1]...,q)-lin(s[2]...,q) for q in ST])
const EDGE=[0,.004,.012,.03,.07,.15,.3,.45,.6,.72,.85,1.0001]; const NW=2(length(EDGE)-1)
function solve(af,a,re)
    solve_coupled_case_viscal(af,a;reynolds=re,ncrit=9.,xtr_top=.01,xtr_bot=.01,repanel=false,viscal_max_iter=120)
end
function lows(r)                                                       # the lowest pressure in each stretch of the wall: upper, then lower
    out=fill(1.,NW)
    for (q,b) in enumerate((r.upper,r.lower)),i in eachindex(b.xc);(0<=b.xc[i]<=1) || continue;w=clamp(searchsortedlast(EDGE,b.xc[i]),1,NW÷2)+(q-1)*(NW÷2);out[w]=min(out[w],1-b.ue[i]^2);end
    out
end
flow(z,k,a)=(af=section(z,k);r=try solve(af,a,RE[k]) catch e;e isa InterruptException && rethrow();nothing end;(r===nothing || !r.provenance.converged) ? (ok=false,cl=NaN,cd=NaN,low=fill(NaN,NW)) : (ok=true,cl=r.cl,cd=r.cd,low=lows(r)))
function matched(z,k,a0);a=a0;f=nothing;for _ in 1:6;f=flow(z,k,a);f.ok || return a,f;abs(f.cl-CL[k])<2e-5 && break;a+=(CL[k]-f.cl)/.112;end;a,f;end
const OFF=D==0 ? [0.] : [0.,-D,D]
function state(z,A0);A=copy(A0);S=Matrix{Any}(undef,6,length(OFF))
    Threads.@threads :dynamic for k in PTS;A[k],S[k,1]=matched(z,k,A0[k]);end
    Threads.@threads :dynamic for (k,o) in [(k,o) for k in PTS for o in 2:length(OFF)];S[k,o]=flow(z,k,A[k]+OFF[o]);end
    A,S
end
good(S)=all(S[k,o].ok for k in PTS for o in eachindex(OFF))
viol(S)=maximum(maximum(-SIG[k].-S[k,o].low) for k in PTS for o in eachindex(OFF))
function gradient(z,A,S);n=NM+6;H=.05;h=vcat(fill(.2,NM),fill(.1,6))
    jobs=vcat([(:a,k,o,0) for k in PTS for o in eachindex(OFF)],[(:z,k,o,j) for k in PTS for o in eachindex(OFF) for j in vcat(1:NM,NM+k)]);R=Vector{Any}(undef,length(jobs))
    Threads.@threads :dynamic for i in eachindex(jobs);w,k,o,j=jobs[i];R[i]=w==:a ? flow(z,k,A[k]+OFF[o]+H) : (y=copy(z);y[j]+=h[j];flow(y,k,A[k]+OFF[o]));end
    J=Dict((k,o)=>zeros(NW,n) for k in PTS for o in eachindex(OFF));Ca=Dict();ca=Dict()
    for (i,(w,k,o,j)) in enumerate(jobs);w==:a && (Ca[k,o]=(R[i].low-S[k,o].low)/H;ca[k,o]=(R[i].cl-S[k,o].cl)/H);end
    for (i,(w,k,o,j)) in enumerate(jobs);w==:z || continue;o==1 && (ca[k,-j]=(R[i].cl-S[k,1].cl)/h[j]);end
    bad=0
    for (i,(w,k,o,j)) in enumerate(jobs);w==:z || continue;v=(R[i].low-S[k,o].low)/h[j]-Ca[k,o]*ca[k,-j]/ca[k,1];all(isfinite,v) ? (J[k,o][:,j]=v) : (bad+=1);end
    J,bad
end
function main()
    z=vcat(zeros(NM),FLAP0);haskey(kv,"start") && (z=vec(readdlm(kv["start"])));A=[1.2,1.2,.6,1.3,.8,.9];T0=key("thick",1.).*thick(X0,Y0);box=key("box",1.)
    t0=time();A,S=state(z,A);good(S) || error("the start has a flow without a solution");t=viol(S);TG=reduce(hcat,[thick(X0,Y0.+SC.*MODES[j])-thick(X0,Y0) for j in 1:NM])
    show1(it)=(@printf("it %2d  t %+.4f  box %.2f  %.0f s | ",it,t,box,time()-t0);for k in PTS;@printf("p%d %.2f fl %+.1f cd %.5f [%s] ",k,A[k],z[NM+k],S[k,1].cd,join([@sprintf("%+.3f",minimum(S[k,o].low)+SIG[k]) for o in eachindex(OFF)]," "));end;println();flush(stdout))
    show1(0);last=t
    for it in 1:key("iters",25)
        J,bad=gradient(z,A,S);n=NM+6;rows=Vector{Float64}[];rhs=Float64[]
        for k in PTS,o in eachindex(OFF),w in 1:NW;S[k,o].low[w]>0.2 && continue;push!(rows,vcat(-J[k,o][w,:],-1.));push!(rhs,SIG[k]+S[k,o].low[w]);end      # -sig - low - J dz <= t
        th=thick(outline(z)...);for s in eachindex(ST);push!(rows,vcat(-TG[s,:],zeros(7)));push!(rhs,th[s]-T0[s]);end
        for k in 1:6;e=zeros(n+1);e[NM+k]=1;push!(rows,e);push!(rhs,8-z[NM+k]);push!(rows,-e);push!(rhs,8+z[NM+k]);end
        took=false
        for _ in 1:6
            BA=reduce(vcat,permutedims.(rows));bnd=vcat(Matrix(1.0I,n,n+1),-Matrix(1.0I,n,n+1))
            H=Matrix(1e-5I,n+1,n+1);g=zeros(n+1);g[end]=1;y,_=qp_ipm(H,g,vcat(BA,bnd),vcat(rhs,fill(box,2n)))
            zn=z+y[1:n];An,Sn=state(zn,A)
            if good(Sn) && viol(Sn)<t-1e-5;z,A,S=zn,An,Sn;gain=(t-viol(Sn))/max(t-y[end],1e-9);t=viol(Sn);gain>.7 && (box=min(2box,8.));gain<.25 && (box/=2);took=true;break;end
            box/=3;box<.004 && break
        end
        show1(it);writedlm(joinpath(@__DIR__,"$(ARGS[1]).z"),z)
        took || (println("no better step");break)
        (it%6==0) && (last-t<3e-4 ? (println("settled");break) : (last=t))
        time()-t0>key("wall",600.) && (println("time limit");break)
    end
    x,y=outline(z);@printf("END %s d %.3f t %+.5f thickness %s bad gradients last\n",ARGS[1],D,t,join([@sprintf("%.4f",v) for v in thick(x,y)]," "))
    writedlm(joinpath(@__DIR__,"$(ARGS[1]).dat"),[x y])
end
main()
