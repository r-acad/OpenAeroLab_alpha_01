# Shared set-up of the C+H (two-block) Newton prototype: public sources, the private pair march, cases and solver builders.
using Dates,Printf,Serialization,LinearAlgebra,Statistics,TOML,SparseArrays
using KernelAbstractions,StaticArrays,WriteVTK
const LBM_F=Float32
const CH=@__DIR__
const WS=normpath(joinpath(CH,"..","..","..",".."))
const REPO=joinpath(WS,"01_PUBLIC_PROJECT_REPOSITORY")
const REFDIR=joinpath(REPO,"apps","airfoil_web","data","references")
include(joinpath(REPO,"src","collision","lattice.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_gen.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_metrics.jl"))
include(joinpath(REPO,"src","compressible","cmesh_solver_ka.jl"))
const M=CMeshSolverKA
const KA=KernelAbstractions
# the two-block march is public since 14 Nov 2026 (src/compressible/cmesh_steady_newton_pair_ka.jl); pair_newton.jl here is the frozen prototype
include(joinpath(CH,"..","transonic","mesh_regular.jl"))

const CASES=Dict(
    "case9"=>(foil="rae2822_agard.dat",mach=0.734,re=6.5e6,alpha=2.79,trip=0.03,viscosity=:constant_dynamic,temp=288.15,label="RAE 2822, AGARD Case 9"),
    "oat15a_2.5"=>(foil="onera_oat15a.dat",mach=0.73,re=3.0e6,alpha=2.5,trip=0.07,viscosity=:sutherland,temp=271.0,label="ONERA OAT15A, alpha 2.5 deg"),
    "oat15a_3.0"=>(foil="onera_oat15a.dat",mach=0.73,re=3.0e6,alpha=3.0,trip=0.07,viscosity=:sutherland,temp=271.0,label="ONERA OAT15A, alpha 3.0 deg"),
    "oat15a_1.5"=>(foil="onera_oat15a.dat",mach=0.73,re=3.0e6,alpha=1.5,trip=0.07,viscosity=:sutherland,temp=271.0,label="ONERA OAT15A, alpha 1.5 deg"))

"Marched mesh of a case; C+H when the section is blunt."
function case_mesh(C;n_foil=1152,n_wake=192,n_normal=128,te_ds=1e-3,wake_aspect=200.0)
    dn1=.7/(C.re*sqrt((.026*C.re^(-1/7))/2))
    af=CMeshGen.read_airfoil_dat(joinpath(REFDIR,C.foil))
    m=regular_transonic_mesh(af;n_foil,n_wake,n_normal,dn1,alpha_deg=C.alpha,te_ds,wake_aspect).mesh
    (X=m.X,Y=m.Y,NIW=m.NIW,NIF=m.NIF,NI=m.NI,NJ=m.NJ,strip=m.strip)
end
"A prepared Float64 CPU block. `trip` < 0: no trip (fully turbulent), used for the strip."
function case_solver(C,nd;limiter=:venkat_chord,kappa=0.2f0,trip=C.trip)
    T=Float64
    met=CMeshMetrics.build_metrics(nd.X,nd.Y,nd.NIW,nd.NIF;trip_upper=max(trip,0.0),trip_lower=max(trip,0.0),trip_side=trip<0 ? :y_sign : :wall_order,scalar_type=T)
    cx,cy,cz,qw,_,_=build_d3q39_static(T)
    s=M.build_sol_ka(KA.CPU(),met;drot=T(2),cxv=cx,cyv=cy,czv=cz,wv=qw,scalar_type=T)
    s.wall_flux=true;s.fullvisc=Int32(1)
    M.set_airfoil_muscl_ka!(s,nd.X,nd.Y;limiter,smooth_coefficient=kappa)
    M.set_freestream_ka!(s,C.mach,C.alpha);s.nu_lam=hypot(s.uxi,s.uyi)/C.re
    C.viscosity===:sutherland ? M.set_air_sutherland_ka!(s,C.temp) : M.set_air_constant_dynamic_ka!(s)
    M.set_sst_ka!(s;tu_inf=0.001,mu_t_ratio=0.1);M.applyBC_ka!(s,Int32(2));M.prepare_dt_ka!(s,.45f0)
    M.sst_step_ka!(s;corrected_wall_metric=true)
    s
end
