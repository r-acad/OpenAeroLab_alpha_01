# make_copy.jl: scratch copy of JXfoil with NFoil's/RFOIL's closure changes behind JXfoil.RF (off by default). Source: worktree st3 (branch stall-freeze, JXfoil as in main)
const T = "<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE"; include(joinpath(T, "edlib.jl"))
const D = joinpath(T, "ext_nfoil_jx", "JXfoil"); ispath(D) && error("$D exists"); mkpath(dirname(D)); cp(joinpath(T, "st3", "third_party", "JXfoil"), D)
s(f) = joinpath(D, "src", f)
ed(s("viscous_closure.jl"), ["struct BLModelParams\n" => """
mutable struct RFSwitch; ga::Float32; gb::Float32; klag::Bool; end
const RF = RFSwitch(6.70f0, 0.75f0, false)      # NFoil review, 28 Dec 2026
@inline rf_c(T) = RF.gb == 0.75f0 ? T(1.333) : T(1 / Float64(RF.gb))
@inline rf_k(hk, k0) = RF.klag ? oftype(hk, 4.625) - oftype(hk, 0.975) * tanh(oftype(hk, 0.8) * hk - oftype(hk, 4.48)) : oftype(hk, k0)
@inline rf_dk(hk) = RF.klag ? -oftype(hk, 0.78) * (one(hk) - tanh(oftype(hk, 0.8) * hk - oftype(hk, 4.48))^2) : zero(hk)

struct BLModelParams
""", "    gacon::Real = 6.70f0,\n    gbcon::Real = 0.75f0," => "    gacon::Real = RF.ga,\n    gbcon::Real = RF.gb,"])
ed(s("viscous_interval.jl"), ["scc = model.sccon * T(1.333) / max(one(T) + usa, eps)" => "scc = rf_k(hka, model.sccon) * rf_c(T) / max(one(T) + usa, eps)"])
ed(s("viscous_solver.jl"), ["scc = _FT(model.sccon) * _FT(1.333) / max(_FT(1) + usa, eps)" => "scc = rf_k(hka, model.sccon) * rf_c(_FT) / max(_FT(1) + usa, eps)",
    "        z_hka = dea * _FT(2) * uq_hka * dxi * _FT(model.duxcon)\n" => "        z_hka = dea * _FT(2) * uq_hka * dxi * _FT(model.duxcon)\n        RF.klag && (z_hka += scc / rf_k(hka, model.sccon) * rf_dk(hka) * (cqa - sa * ald) * dxi)\n"])
ed(s("xfoil_blsys.jl"), ["gacon = XFT(6.70); gbcon = XFT(0.75);" => "gacon = XFT(RF.ga); gbcon = XFT(RF.gb);",
    "scc=par.sccon*XFT(1.333)/(XFT(1)+usa);" => "scc=rf_k(hka,par.sccon)*rf_c(XFT)/(XFT(1)+usa);",
    "z_hka=dea*XFT(2)*uq_hka*dxi*par.duxcon;" => "z_hka=dea*XFT(2)*uq_hka*dxi*par.duxcon; RF.klag && (z_hka+=scc/rf_k(hka,par.sccon)*rf_dk(hka)*(cqa-sa*ald)*dxi);"])
ed(s("viscous_solver.jl"), ["    cdp = 2.0 * thwake * (uewake / qinf)^(0.5 * (5.0 + shwake))\n    return max(cdp, 0.0)\nend\n\nfunction _viscal_transition_xc(" =>
    "    cdp = 2.0 * thwake * (uewake / qinf)^(0.5 * (5.0 + shwake))\n    RFWAKE[max(cdp, 0.0)] = (thwake, dswake, uewake / qinf)      # wake end of every drag value given out, for the drag correction (NFoil review)\n    return max(cdp, 0.0)\nend\nconst RFWAKE = Dict{Float64,NTuple{3,Float64}}()\n\nfunction _viscal_transition_xc("])
