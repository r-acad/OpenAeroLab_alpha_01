# score_sa3.jl : rule SA-3 (plan, 29 Dec 2026): SST and Spalart-Allmaras against the tunnels at the points that rule SA-2 names; reads the logs
using Printf
rd(f)=(d=Dict{Float64,Float64}();isfile(f) || return d;for l in eachline(f);m=match(r"^CASE \S+ alpha +([-\d.]+) .*? cells STEADY .*? CL ([-\d.]+) CD",l);m===nothing || (d[parse(Float64,m[1])]=parse(Float64,m[2]));end;d)
H=joinpath(@__DIR__,"..","results","hybrid");L(n)=rd(joinpath(H,"me_$n.log"));sst40=merge(L("gaw1_40f"),L("gaw1_40s"));c1=merge(L("gaw1_C1_re062"),L("gaw1_C1_re062b"))
T=[("first tunnel, 40 deg",sst40,L("gaw1_40s_sa"),[(0.,2.838),(4.,3.281),(8.,3.619),(10.,3.646)],(3.648,10.2)),("second tunnel, C1, 40 deg",c1,L("gaw1_C1_re062_sa"),[(0.,2.417),(4.,2.858)],(3.08,8.)),("second tunnel, B4, 30 deg",L("gaw1_B4_re062"),L("gaw1_B4_re062_sa"),[(0.,2.140),(4.,2.623)],(3.14,10.)),
 ("slot 2 %, 35 deg",L("gaw30_g02s"),L("gaw30_g02s_sa"),[(.1,2.781),(5.3,3.319)],(3.564,10.4)),("slot 3 %, 35 deg",merge(L("gaw30_g03s"),L("gaw30_g03s_top")),L("gaw30_g03s_sa"),[(.1,2.775),(5.3,3.313)],(3.702,10.4)),("slot 5 %, 35 deg",L("gaw30_g05s"),L("gaw30_g05s_sa"),[(.1,2.407),(5.3,2.974)],(3.384,10.4))]
n=[0,0];k=[0,0];for (t,a,b,p,top) in T
    println(t);for (x,m) in p;s=[haskey(d,x) ? 100(d[x]/m-1) : NaN for d in (a,b)];n.+=isfinite.(s);k.+=abs.(s).<=5;@printf("  %5.1f  tunnel %.3f  SST %+6.1f %%  SA %+6.1f %%\n",x,m,s...);end
    for (q,d) in (("SST",a),("SA",b));isempty(d) && continue;i=argmax(d);@printf("  largest %-3s %.3f at %.1f (tunnel %.3f at %.1f): %+.1f %%%s\n",q,d[i],i,top...,100(d[i]/top[1]-1),i==maximum(keys(d)) ? ", still rising at the last angle computed" : "");end
end;println("within 5 %: SST $(k[1]) of $(n[1]), SA $(k[2]) of $(n[2])")
