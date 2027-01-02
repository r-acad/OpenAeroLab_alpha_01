# jx_equations.jl (30 Dec 2026, cross-transfer R1): which boundary-layer equations the design tools' JXfoil solves. JXfoil's own default became :rfoil on
# 28 Dec 2026 (public main 8ed5a1a). The limits of these tools (largest lift, separation sensors, control power) were calibrated with XFOIL's own equations,
# so they keep them unless the environment names others: JXFOIL_EQUATIONS=rfoil. A JXfoil from before that day has no such choice and is XFOIL's.
# With XFOIL's equations a closed trailing edge (opening below 0.0001 chord) gives too little lift with friction (third_party/JXfoil/README.md, "A closed
# trailing edge"): open it by 0.0002 to 0.0005 chord, or take JXFOIL_EQUATIONS=rfoil.
const JX_EQUATIONS = Symbol(get(ENV, "JXFOIL_EQUATIONS", "xfoil"))
JX_EQUATIONS in (:xfoil, :rfoil) || error("JXFOIL_EQUATIONS is xfoil or rfoil, not $JX_EQUATIONS")
const JX_MODEL = if :equations in Base.kwarg_decl(only(methods(JXfoil.BLModelParams, ())))
    JXfoil.BLModelParams(; equations=JX_EQUATIONS)
else
    JX_EQUATIONS === :xfoil || error("this JXfoil has XFOIL's equations only"); JXfoil.BLModelParams()
end
