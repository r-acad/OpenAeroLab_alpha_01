# layer_stress.jl: the shear stress that the layer given at the inflow must carry at 0.3 of its thickness, from the momentum balance of a growing flat-plate layer
using Printf; include("hbox_layer.jl")
const U=.08; const M=300; const NU=U*M/936000
function shear(del; n=4000)
    g(d)=(r=layer(U,NU,d); (r[1],r[2]))
    ut,f=g(del); y=range(0,1.6del;length=n+1); th(ff,d)=(s=0.; for k in 1:n; a=(ff((y[k]+y[k+1])/2))/U; a=min(a,1); s+=a*(1-a)*step(y); end; s)
    e=.01del; u1,f1=g(del-e); u2,f2=g(del+e); dthdd=(th(f2,del+e)-th(f1,del-e))/2e; dddx=(ut/U)^2/dthdd         # the layer grows as the friction asks
    q(ff,s)=min(ff(max(s,1e-9)),U); ux=[(q(f2,s)-q(f1,s))/2e*dddx for s in y]; u=[q(f,s) for s in y]; v=zeros(n+1); t=zeros(n+1); t[1]=ut^2
    for k in 1:n; v[k+1]=v[k]-(ux[k]+ux[k+1])/2*step(y); t[k+1]=t[k]+((u[k]*ux[k]+u[k+1]*ux[k+1])/2*step(y)+(v[k]+v[k+1])/2*(u[k+1]-u[k])); end
    [t[1+round(Int,a*del/step(y))]/ut^2 for a in (.1,.2,.3,.5,.8,1.,1.5)], ut
end
for d in (.09M,.1M); s,ut=shear(d); @printf("layer %.3f chord, friction x 1000 %.3f: stress over friction at 0.1 0.2 0.3 0.5 0.8 1.0 1.5 of the layer: %s\n",d/M,2000*(ut/U)^2,join([@sprintf("%.3f",a) for a in s]," ")); end
