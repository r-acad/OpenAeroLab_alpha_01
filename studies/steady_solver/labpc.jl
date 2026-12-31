# A hook for prototype preconditioners in the coupled solve (development only; the solver files are not changed).
isdefined(P,:LAB_PC) || P.eval(quote
    const LAB_PC=Ref{Any}(nothing)
    cpl_fgmres!(cw::CoupledWork,w,m::PBMesh,bc,cfg)=LAB_PC[]===nothing ? _cpl_fgmres!(cw,w,m,bc,cfg,cpl_apply!,cpl_precond!,cpl_dot) :
        (f=LAB_PC[](cw,w,m,bc,cfg);Base.invokelatest(_cpl_fgmres!,cw,w,m,bc,cfg,cpl_apply!,f,cpl_dot))
end)
