# read_family.jl <results folder of the family> [<band folder> ...] : rules T1 to T5 of PLAN.md from the stored walls and histories of every mesh
using Serialization,Printf,TOML
rows(f)=(L=[split(l,',') for l in eachline(f)];Dict(strip(n)=>[strip(l[k]) for l in L[2:end]] for (k,n) in enumerate(L[1])))
num(d,n)=parse.(Float64,d[n])
"Loads of one mesh from its wall file: lift, drag and its two parts, moment about the quarter chord, place of the shock on the upper side."
function wall(dir,k,mach,alpha)
    nd=deserialize(joinpath(dir,"mesh_nodes.jls"));X=Float64.(nd.X[1:k:end,1]);Y=Float64.(nd.Y[1:k:end,1]);a=nd.NIW÷k+1;n=nd.NIF÷k;s=rows(joinpath(dir,"surface_L$k.csv"));cp=num(s,"cp");cf=num(s,"cf");up=s["surface"].=="upper";x=num(s,"x")
    length(cp)==n||error("wall file and mesh differ");fx=fy=gx=gy=m=0.0
    for q in 1:n
        i=a+q-1;ex,ey=X[i+1]-X[i],Y[i+1]-Y[i];px,py=cp[q]*ey,-cp[q]*ex;t=cf[q]*(up[q] ? 1 : -1);l=hypot(ex,ey);hx,hy=t*ex/l*l,t*ey/l*l;xm,ym=(X[i+1]+X[i])/2,(Y[i+1]+Y[i])/2
        fx+=px;fy+=py;gx+=hx;gy+=hy;m-=(xm-.25)*(py+hy)-ym*(px+hx)
    end
    c,z=cosd(alpha),sind(alpha);cpstar=2/(1.4mach^2)*(((1+.2mach^2)/1.2)^3.5-1);u=findall(up);j=findlast(q->cp[u[q]]<cpstar<=cp[u[q+1]],1:length(u)-1)
    sh=x[u[j]]+(cpstar-cp[u[j]])/(cp[u[j+1]]-cp[u[j]])*(x[u[j+1]]-x[u[j]])
    (lift=(fy+gy)*c-(fx+gx)*z,drag=(fx+gx)*c+(fy+gy)*z,pressure=fx*c+fy*z,friction=gx*c+gy*z,moment=m,shock=sh)
end
"Range of lift and drag over the last 100 steps, and the largest imbalance of the flow equations against its start."
function calm(dir,k,l);h=rows(joinpath(dir,"history_L$k.csv"));s=num(h,"step");w=s.>s[end]-100;r=maximum(num(h,n)[end]/l["cold_reference_six"][q] for (q,n) in enumerate(("rho","mx","my","E")));e(n)=(v=num(h,n)[w];maximum(v)-minimum(v));(e("CL"),e("CD"),r);end
"Order and uncertainty of the fine mesh and of the middle one, as the plan says: coarse, middle, fine."
function family(c,m,f)
    R=(f-m)/(m-c);d=max(abs(f-m),abs(m-c),abs(f-c));p=R>0 ? log2(1/R) : NaN;ok=0<R<1&&p>=1;q=min(p,p>2.1 ? 2.0 : p);e=ok ? f+(f-m)/(2^q-1) : NaN
    Uf=ok ? 1.25abs(f-m)/(2^q-1) : 3d;(;R,p,extrapolated=e,fine=Uf,middle=ok ? abs(m-e)+Uf : 3d)
end
dir=ARGS[1];T=TOML.parsefile(joinpath(dir,"summary.toml"));C=T["conditions"];K=[l["coarsening"] for l in T["levels"]];W=Dict(k=>wall(dir,k,C["Mach"],C["alpha_deg"]) for k in K)
for l in T["levels"];k=l["coarsening"];w=W[k];a,b,r=calm(dir,k,l)
    @printf("mesh 1/%d, %7d cells, %4d steps, %5.0f s: lift %.6f (%.6f) drag %.7f (%.7f) = pressure %.7f + friction %.7f, moment %.6f, shock %.5f\n    last 100 steps: lift within %.1e, drag within %.1e; imbalance %.1e of its start; driver: loads settled %s, all settled %s\n",k,l["cells"],l["steps"],l["seconds"],w.lift,l["CL"],w.drag,l["CD"],w.pressure,w.friction,w.moment,w.shock,a,b,r,l["loads_settled"],l["loads_stable"]);end
if length(K)==3
    println("\nquantity   coarse      middle      fine        R       order   extrapolated  U fine     U middle");for n in keys(W[1]);v=[getproperty(W[k],n) for k in (4,2,1)];g=family(v...);@printf("%-9s %10.6f  %10.6f  %10.6f  %6.3f  %6.2f  %10.6f  %.2e (%.2f %%)  %.2e (%.2f %%)\n",n,v...,g.R,g.p,g.extrapolated,g.fine,100g.fine/abs(v[3]),g.middle,100g.middle/abs(v[2]));end
    dl=min(abs(W[1].lift-W[2].lift),abs(W[2].lift-W[4].lift));dd=min(abs(W[1].drag-W[2].drag),abs(W[2].drag-W[4].drag));for l in T["levels"];a,b,_=calm(dir,l["coarsening"],l);println("T1 mesh 1/",l["coarsening"],": ",l["loads_stable"] ? "settled by the driver's test" : a<.02dl&&b<.02dd ? "settled by the range of the last 100 steps" : "NOT settled");end
end
if length(ARGS)>1
    B=Dict(basename(rstrip(d,'/'))=>(t=TOML.parsefile(joinpath(d,"summary.toml"))["conditions"];wall(d,2,t["Mach"],t["alpha_deg"])) for d in ARGS[2:end]);println("\non the middle mesh");m=W[2]
    for n in (:lift,:drag,:moment,:shock);g(k)=getproperty(B[k],n);z=getproperty(m,n);sa=g("band_sa")-z;al=(g("band_a+")-g("band_a-"))/2;ma=g("band_m")-z;@printf("%-7s %.6f  other model %+.6f  0.1 degree %+.6f  Mach 0.730 %+.6f  band of the input %.6f\n",n,z,sa,al,ma,hypot(al,ma));end
end
