# Wall faces of a block with the arithmetic of the solver's own load integral (loads_ka: no-slip gas wall, full
# viscous terms), as apps/airfoil_web/src/workers/newton_worker.jl (`_newton_wall`) does: position, pressure
# coefficient, skin-friction coefficient (signed along the face tangent from the trailing edge's lower side to its
# upper side), first-cell y+, and the pressure and friction parts of lift and drag.
function wall_loads(M,s,X,Y)
    g=s.g;faces=s.NIW+1:s.NIW+s.NIF;gr=(first(faces)+g):(last(faces)+g)
    rw,uw,vw,tw=map(a->Float64.(Array(view(a,gr,g+1))),(s.rho,s.ux,s.uy,s.T))
    cs2=Float64(M._gas_cs2(eltype(s.rho)))
    speed=hypot(Float64(s.uxi),Float64(s.uyi));q=.5*Float64(s.rho_inf)*speed^2
    pinf=cs2*Float64(s.rho_inf)*Float64(s.T_inf)
    n=length(faces);x=zeros(n);y=zeros(n);cp=zeros(n);cf=zeros(n);yplus=zeros(n)
    fxp=0.;fyp=0.;fxf=0.;fyf=0.
    for (k,i) in enumerate(faces)
        sx=Float64(s.Sjx1_h[i]);sy=Float64(s.Sjy1_h[i]);sf=hypot(sx,sy)
        pressure=rw[k]*cs2*tw[k]
        d1=.5*Float64(s.vol1_h[i])/sf+1e-30
        mudyn=(s.air_sutherland!=Int32(0) ? Float64(s.rho_inf)*Float64(s.nu_lam) : rw[k]*Float64(s.nu_lam))*Float64(M._mufac(tw[k],s.suth))
        tx,ty=M._wall_stokes_traction(uw[k],vw[k],sx/sf,sy/sf,mudyn*sf/d1)     # force on the body from this face
        x[k]=.5*(X[i,1]+X[i+1,1]);y[k]=.5*(Y[i,1]+Y[i+1,1]);cp[k]=(pressure-pinf)/q
        ex=X[i+1,1]-X[i,1];ey=Y[i+1,1]-Y[i,1];el=hypot(ex,ey)
        tau=(Float64(tx)*ex+Float64(ty)*ey)/el/sf                               # shear stress along the face direction
        cf[k]=tau/q;yplus[k]=d1*sqrt(abs(tau)/rw[k])/(mudyn/rw[k])
        fxp-=pressure*sx;fyp-=pressure*sy;fxf+=Float64(tx);fyf+=Float64(ty)
    end
    ca,sa=Float64(s.ca),Float64(s.sa)
    coefficients(fx,fy)=((fy*ca-fx*sa)/q,(fx*ca+fy*sa)/q)
    clp,cdp=coefficients(fxp,fyp);clf,cdf=coefficients(fxf,fyf)
    (;x,y,cp,cf,yplus,cl_pressure=clp,cd_pressure=cdp,cl_friction=clf,cd_friction=cdf)
end
