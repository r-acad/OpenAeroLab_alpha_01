# Validation cases of the kinetic-scheme compressible solver (public src/compressible, Newton-Krylov march with SST)
# on the public marched mesh. One job: fresh process, fresh mesh, cold start with mesh sequencing, exports.
# CPU, Float64. Sharp trailing edges (one C block); blunt sections go through drive_pair.jl.
#   julia --startup-file=no --threads=16 --project=src drive_case.jl
# Environment (JOB_*):
#   CASE      a preset below; ALPHA, MACH, RE, TRIP override its values (TRIP 0 = fully turbulent)
#   NFOIL (1152), NWAKE (192), NNORMAL (128): fine-level cells; FAR (30) chords; WAKE_ASPECT (200); YPLUS (0.7)
#   LIMITER   unlimited | venkat_chord (the default above Mach 0.3, as in the app); KAPPA its smoothing coefficient (0.2)
#   LOAD_TOLS (1e-5,1e-5,1e-5): relative steadiness of CL and CD that stops each level; NSTEPS (300,300,400)
#   TU, MUT: freestream turbulence intensity and eddy-viscosity ratio; CFLMAX (1e3), LINTOL (0.3), VORTEX (0.3), GROWTH (1.5), TAG
#   The face flux is the app's (flux_default.jl) unless LUDWIG_KINETIC_FLUX names another; summary.toml records it.
#   RES_TOL (Inf): when finite, settled loads stop a level only once the largest flow residual / cold is below it (17 Nov 2026)
const JOB_START=parse(Float64,get(ENV,"JOB_START_EPOCH",string(time())))
using Dates,Printf,Serialization,LinearAlgebra,Statistics,TOML,SparseArrays
using KernelAbstractions,StaticArrays,WriteVTK
const LBM_F=Float32
const HERE=@__DIR__
# REPO (3 Dec 2026, opt-in): the solver source tree (JOB_REPO, e.g. a worktree of a development branch); default the public repository
const REPO=get(ENV,"JOB_REPO",normpath(joinpath(HERE,"..","..")))
const REFDIR=joinpath(REPO,"apps","airfoil_web","data","references")
env(k,d)=get(ENV,"JOB_"*k,d)
# NACA 0012 of the NASA Turbulence Modeling Resource: the closed (sharp) trailing-edge form, chord 1.
const CASES=Dict(
    "naca0012"=>(foil=:naca0012_tmr,mach=0.15,re=6.0e6,alpha=0.0,trip=0.0,viscosity=:sutherland,temp=300.0,limiter="unlimited",label="NACA 0012 (TMR, sharp), M 0.15, Re 6e6, fully turbulent"),
    "case9"=>(foil="rae2822_agard.dat",mach=0.734,re=6.5e6,alpha=2.79,trip=0.03,viscosity=:constant_dynamic,temp=288.15,limiter="venkat_chord",label="RAE 2822, AGARD Case 9"),
    "case10"=>(foil="rae2822_agard.dat",mach=0.754,re=6.2e6,alpha=2.81,trip=0.03,viscosity=:constant_dynamic,temp=288.15,limiter="venkat_chord",label="RAE 2822, AGARD Case 10 (corrected conditions of the EUROVAL set)"),
    "case6"=>(foil="rae2822_agard.dat",mach=0.729,re=6.5e6,alpha=2.31,trip=0.03,viscosity=:sutherland,temp=460*5/9,limiter="venkat_chord",label="RAE 2822, NASA Case 6"))
const CASE=env("CASE","naca0012");const C0=CASES[CASE]
num(k,d)=parse(Float64,env(k,string(d)))
const C=(;foil=C0.foil,mach=num("MACH",C0.mach),re=num("RE",C0.re),alpha=num("ALPHA",C0.alpha),trip=num("TRIP",C0.trip),
          viscosity=C0.viscosity,temp=C0.temp,label=C0.label)
const LIMITER=env("LIMITER",C.mach>0.3 ? "venkat_chord" : C0.limiter);const KAPPA=parse(Float32,env("KAPPA","0.2"))
const CFLMAX=num("CFLMAX",1e3);const LINTOL=num("LINTOL",0.3);const VORTEX=num("VORTEX",0.3);const GROWTH=num("GROWTH",1.5)
# Linear solver of the Newton march (defaults = every job before 16 Nov 2026): GMRES cap, preconditioner blocks, Roe floor
const MAXIT=parse(Int,env("MAXIT","60"));const BLOCKS=Symbol(env("BLOCKS","roe"));const DELTA=num("DELTA",0.3)
const LOAD_TOLS=Tuple(parse.(Float64,split(env("LOAD_TOLS","1e-5,1e-5,1e-5"),',')))
const RES_TOL=num("RES_TOL",Inf)
const NSTEPS=Tuple(parse.(Int,split(env("NSTEPS","300,300,400"),',')))
# LEVELS: the coarsenings to run, e.g. 4,2,1 (default) or 4 alone for a quick check; WALLMETRIC: the SST wall-metric option
const LEVELS=Tuple(parse.(Int,split(env("LEVELS","4,2,1"),',')));const WALLMETRIC=env("WALLMETRIC","true")=="true"
const NFOIL=parse(Int,env("NFOIL","1152"));const NWAKE=parse(Int,env("NWAKE","192"));const NNORMAL=parse(Int,env("NNORMAL","128"))
# Freestream turbulence: the reference site's values for its NACA 0012 case (intensity 0.052 %, eddy-viscosity ratio 0.009);
# the app's values elsewhere.
const TU=num("TU",CASE=="naca0012" ? 5.164e-4 : 0.001);const MUT=num("MUT",CASE=="naca0012" ? 0.009 : 0.1)
# Untripped (TRIP 0): build_metrics ramps the SST production from 0 at the trip station to 1 over 0.02 c, so a trip at
# x = 0 is NOT fully turbulent (production cut over the first 2 % of chord; jobs before 15 Nov 2026 ran that way).
# FULLTURB=1 (default) puts the station far upstream, production on everywhere; FULLTURB=0 reproduces the old jobs.
const TRIP0=num("FULLTURB",1.0)>0 ? -10.0 : 0.0
# TRIP_UPPER, TRIP_LOWER (4 Dec 2026; default TRIP for both, unchanged): separate trip stations (x/c) for the two surfaces, e.g. the
# transition points of an e^N analysis (development notes section 119: the design route for laminar flow)
const TRIPU=num("TRIP_UPPER",C.trip);const TRIPL=num("TRIP_LOWER",C.trip)
const FAR=num("FAR",30.0);const WAKE_ASPECT=num("WAKE_ASPECT",200.0);const YPLUS=num("YPLUS",0.7)
# Turbulence model: sst (default, every job before 19 Nov 2026) or sa (Spalart-Allmaras, nu-tilde_inf = SA_RATIO nu_inf)
# TRANS (3 Dec 2026, opt-in; default none): transition model. aft: the amplification-factor transport model SA-AFT (needs TURB=sa;
# cmesh_steady_newton_aft_ka.jl) with NCRIT (9), AFT_VARIANT (2017b | 2019b) and AFT_FCRITW (0: the reference step in Fcrit; w > 0 a
# smooth switch) and AFT_ONSETW (0: the reference min/max in Fonset; w_o > 0 softplus forms); its SA free stream is SA_RATIO = 0.1 unless set. The transition locations and the AFT residuals go to the summary
# ("transition"), the wall columns to transition.csv, the fields aft_n and aft_g to final_state.jls.
const TRANS=env("TRANS","none");const NCRIT=num("NCRIT",9.0);const AFT_VARIANT=env("AFT_VARIANT","2017b");const AFT_FCRITW=num("AFT_FCRITW",0.0)
const AFT_ONSETW=num("AFT_ONSETW",0.0)
# AFT_H12W, AFT_DMAX (3 Dec 2026; 0: the reference): smooth H12 clamps of that width, wall distance d/(1 + d/AFT_DMAX) in H_L
const AFT_H12W=num("AFT_H12W",0.0);const AFT_DMAX=num("AFT_DMAX",0.0)
# AFT_DPROD (3 Dec 2026; 0: the reference): the production of n cut off beyond that wall distance (smoothly, (1 - (d/d_c)^2)^2)
const AFT_DPROD=num("AFT_DPROD",0.0)
# AFT_OMEGAEPS (3 Dec 2026; 0: |omega|): the AFT rows' vorticity magnitude as sqrt(omega^2 + e^2) - e
const AFT_OMEGAEPS=num("AFT_OMEGAEPS",0.0)
# AFT_C1 (4 Dec 2026, diagnostic; 100: the reference): the onset rate c1 of the g equation
const AFT_C1=num("AFT_C1",100.0)
# W1.14 a3 (16 Dec 2026; transition_aft/w114_route_a/A3_TEXT.md T19; every key unset: the march as before, the same call of
# set_newton_aft!): AFT_SMOOTH (none | ks: AFT-S, needs AFT_VARIANT=2019b and the three widths 0) with AFT_FSMOOTH (300), AFT_PKS
# (100), AFT_H12MAX (20), passed only with ks (else the plain model's H12 clamp would change; set without ks they are refused);
# AFT_LT_UPPER, AFT_LT_LOWER (route (a): the transition length L_t per surface in chords; 0 = off) and AFT_LT_EPS (e of |u|_e,
# 1e-3), passed when one of the three is set. The summary's transition record gains smooth, f_smooth, p_ks, h12max, lt_upper,
# lt_lower and lt_eps (the values the registered model holds), and the summary the md5 of final_state.jls (md5sum, after the
# file is written), the tree's archived commit (JOB_TREE_COMMIT, set by the a3 launcher a3_run.sh; "unset" otherwise) and every
# JOB_ key of the run (job_keys). final_state.jls is unchanged and still written before summary.toml.
const AFT_SMOOTH=env("AFT_SMOOTH","none")
AFT_SMOOTH in ("none","ks")||error("JOB_AFT_SMOOTH must be none or ks")
const AFT_FSMOOTH=num("AFT_FSMOOTH",300.0);const AFT_PKS=num("AFT_PKS",100.0);const AFT_H12MAX=num("AFT_H12MAX",20.0)
(AFT_SMOOTH=="ks"||!any(k->haskey(ENV,"JOB_"*k),("AFT_FSMOOTH","AFT_PKS","AFT_H12MAX")))||error("JOB_AFT_FSMOOTH, JOB_AFT_PKS and JOB_AFT_H12MAX need JOB_AFT_SMOOTH=ks")
const AFT_LT_UPPER=num("AFT_LT_UPPER",0.0);const AFT_LT_LOWER=num("AFT_LT_LOWER",0.0);const AFT_LT_EPS=num("AFT_LT_EPS",1e-3)
const AFT_LT_SET=any(k->haskey(ENV,"JOB_"*k),("AFT_LT_UPPER","AFT_LT_LOWER","AFT_LT_EPS"))
"The keywords of set_newton_aft! from the a3 keys (empty when their keys are unset: the call is the installed one)."
const AFT_KW=merge(AFT_SMOOTH=="ks" ? (;smooth=:ks,f_smooth=AFT_FSMOOTH,p_ks=AFT_PKS,h12max=AFT_H12MAX) : (;),
                   AFT_LT_SET ? (;lt_upper=AFT_LT_UPPER,lt_lower=AFT_LT_LOWER,lt_eps=AFT_LT_EPS) : (;))
"md5 of a file by md5sum (the tool of every md5 in the ledger); \"md5sum not found\" when it is not on the PATH."
md5file(f)=(p=Sys.which("md5sum");p===nothing ? "md5sum not found" : String(lstrip(split(readchomp(`$p $f`))[1],'\\')))
# TRANS=en (4 Dec 2026, opt-in; development notes section 119, the design route for laminar flow): SA (SA_RATIO 3) with the smooth trip
# at the e^N transition point of each surface read from the march's own wall pressure (transition_en/en_bl.jl: XFOIL's laminar
# integral boundary layer and envelope amplification on the RANS edge velocity; laminar separation if first). From step EN_START
# (40) of each level and every EN_EVERY (20) steps after it, the trips move by EN_RELAX (0.5) of the difference, the trip field
# is rebuilt; each level starts from the trips of the one before (first level: TRIP_UPPER / TRIP_LOWER, else 0.5). The final
# trips, the e^N reading of the final state and their difference go to the summary ("transition").
const EN_START=round(Int,num("EN_START",40));const EN_EVERY=round(Int,num("EN_EVERY",20));const EN_RELAX=num("EN_RELAX",0.5)
const EN_TRIPS=Ref((TRIPU>0 ? TRIPU : 0.5,TRIPL>0 ? TRIPL : 0.5));const EN_LAST=Ref(-1);const EN_LEVEL=Ref(0);const LAST_NODES=Ref{Any}(nothing)
TRANS=="en"&&include(joinpath(HERE,"..","shared","transition","en_bl.jl"))
# EN_RULE (30 Dec 2026, opt-in; cross_20261230/R3.md): stop (default, the reading as before) or low (the low-speed solver's laminar march: fine steps, the waves grow on behind a separation; analysis only)
const EN_RULE=env("EN_RULE","stop");EN_RULE in ("stop","low")||error("EN_RULE must be stop or low")
TRANS=="en"&&EN_RULE=="low"&&include(joinpath(HERE,"..","shared","transition","en_low.jl"))
# EN_SETTLE (30 Dec 2026, opt-in; cross_20261230/R3.md): every (default, a move each EN_EVERY steps as before) or rest: on the last level the trips move only when the flow is at rest with them (largest flow
# residual over the level's cold value <= EN_REST, 1e-5, and the lift steady to 1e-5 over 10 steps; or EN_PATIENCE, 200, steps after the last move), by the low-speed solver's search (transition_en/en_settle.jl).
const EN_SETTLE=env("EN_SETTLE","every");EN_SETTLE in ("every","rest")||error("EN_SETTLE must be every or rest")
const EN_REST=num("EN_REST",1e-5);const EN_PATIENCE=round(Int,num("EN_PATIENCE",200));const EN_REF=Ref{Any}(nothing);const EN_SIDES=Ref{Any}(nothing);const EN_CL=Tuple{Int,Float64}[]
TRANS=="en"&&EN_SETTLE=="rest"&&(include(joinpath(HERE,"..","shared","transition","en_settle.jl"));isfinite(RES_TOL)&&RES_TOL<EN_REST||error("EN_SETTLE=rest needs RES_TOL below EN_REST: else the march may end before the trips have moved"))
en_reading(a...;k...)=EN_RULE=="low" ? en_transition_low(a...;k...) : en_transition(a...;k...)
TRANS in ("none","aft","en")||error("TRANS must be none, aft or en")
const TURB=env("TURB","sst");const SA_RATIO=num("SA_RATIO",TRANS=="aft" ? 0.1 : 3.0);const SA_CB2=Symbol(env("SA_CB2","source"))
TURB in ("sst","sa")||error("TURB must be sst or sa")
(TRANS=="en"&&TURB!="sa")&&error("TRANS=en needs TURB=sa")
TRANS=="aft"&&TURB!="sa"&&error("TRANS=aft needs TURB=sa")
# FOIL_FILE (21 Nov 2026, opt-in): the outline is read from this coordinate file instead of the case's own (the case still sets Mach,
# Reynolds number, viscosity law and limiter); for checking a designed section with the march (stage 21). Unset: as before.
const FOIL_FILE=env("FOIL_FILE","")
# LE_DS (30 Nov 2026, opt-in; unset: the generator's own nose spacing, as before): the fine level's surface spacing at the leading
# edge, chords. The generator sets le_ds = le_ds_factor / max(largest |curvature| within x/c 0.02 of the nose, 1), clamped to
# [8 dn1, 0.001]; with LE_DS the factor is chosen so that le_ds = LE_DS (refused when the clamp or another nose reading would change
# it). For optimiser jobs whose nose may sharpen to a known radius rmin (stage 22, fifteenth form): LE_DS = 0.06 rmin draws a nose of
# that radius at the generator's own resolution (0.06 rad per fine cell) from the start, so the job mesh never falls behind the design.
const LE_DS=parse(Float64,env("LE_DS","NaN"))
# CL_TARGET (29 Nov 2026, opt-in; unset: the march at fixed incidence, as before): a fixed-lift march. On the last level, from its
# step CL_START (40) and then every CL_EVERY steps (10, below the loads window of 20, so that the loads cannot settle while the lift
# is still off), the incidence moves by (CL_TARGET - CL)/CL_SLOPE degrees (CL_SLOPE 0.4 per degree, above the lift-curve slope near
# the design point, so the correction is under-relaxed), at most CL_MAXSTEP (0.1 deg) at a time. Only the free-stream direction
# changes (s.ca, s.sa, s.uxi, s.uyi); the mesh keeps ALPHA's wake direction. The incidence reached is written as
# conditions.alpha_flow_deg in summary.toml (and alpha_flow in final_state.jls); conditions.alpha_deg stays the mesh's.
const CL_TARGET=num("CL_TARGET",NaN);const CL_START=round(Int,num("CL_START",40));const CL_EVERY=round(Int,num("CL_EVERY",10))
const CL_SLOPE=num("CL_SLOPE",0.4);const CL_MAXSTEP=num("CL_MAXSTEP",0.1)
const ALPHA_FLOW=Ref(C.alpha);const LAST_SOLVER=Ref{Any}(nothing);const CL_LAST=Ref(-1)
# ALPHA_RAMP (31 Dec 2026, opt-in; unset: the march at fixed incidence, as before): the largest lift by raising the incidence slowly
# from an attached flow. A list angle:step, e.g. 15:0.1,19.5:0.03: on the last level, from its step CL_START and then every CL_EVERY
# steps, the incidence rises by 0.1 deg up to 15, then by 0.03 deg up to 19.5, and stays there. A cold start near the stall is no
# measure of it: the coarse levels stall several degrees too early and may hand a stalled flow to the last one. ALPHA is then the
# starting angle, which must be low enough for the coarse levels to stay attached. MESH_ALPHA (default ALPHA): the angle the mesh's
# wake lines are drawn for, e.g. the expected angle of largest lift. alpha_flow_deg in summary.toml is the angle at the end.
const ALPHA_RAMP=[Tuple(parse.(Float64,split(p,':'))) for p in split(env("ALPHA_RAMP",""),',';keepempty=false)]
const MESH_ALPHA=num("MESH_ALPHA",C.alpha)
all(p->length(p)==2&&p[2]>0,ALPHA_RAMP)&&issorted(ALPHA_RAMP;by=first)||error("JOB_ALPHA_RAMP must be a list angle:step with rising angles and steps above 0, e.g. 15:0.1,19.5:0.03")
isempty(ALPHA_RAMP)||!isfinite(CL_TARGET)||error("JOB_ALPHA_RAMP and JOB_CL_TARGET both move the incidence: set one")
"Turns the free stream of solver s to a degrees."
function turn_to!(s,a)
    ALPHA_FLOW[]=a
    U=hypot(s.uxi,s.uyi);s.ca=oftype(s.ca,cosd(a));s.sa=oftype(s.sa,sind(a));s.uxi=U*s.ca;s.uyi=U*s.sa
    return
end
"on_row of newton_cold_run with ALPHA_RAMP: the next step of the incidence (last level only)."
function alpha_ramp(k,f,row)
    (k==length(LEVELS)&&row.step>=CL_START)||return
    (CL_LAST[]<0||row.step-CL_LAST[]>=CL_EVERY)||return
    i=findfirst(p->ALPHA_FLOW[]<p[1]-1e-9,ALPHA_RAMP);i===nothing&&return
    CL_LAST[]=row.step;a0=ALPHA_FLOW[];turn_to!(LAST_SOLVER[],min(a0+ALPHA_RAMP[i][2],ALPHA_RAMP[i][1]))
    @printf("  (angle ramp: step %d, incidence %.4f deg gave CL %.7f CD %.7f; now %.4f deg)\n",row.step,a0,row.cl,row.cd,ALPHA_FLOW[]);flush(stdout)
end
"on_row of newton_cold_run in a fixed-lift march: the incidence update described above (last level only)."
function cl_hold(k,f,row)
    (isfinite(CL_TARGET)&&k==length(LEVELS)&&row.step>=CL_START)||return
    (CL_LAST[]<0||row.step-CL_LAST[]>=CL_EVERY)||return
    s=LAST_SOLVER[];CL_LAST[]=row.step
    da=clamp((CL_TARGET-row.cl)/CL_SLOPE,-CL_MAXSTEP,CL_MAXSTEP)
    a=ALPHA_FLOW[]+da;turn_to!(s,a)
    @printf("  (fixed lift: step %d, CL %.7f against %.7f: incidence %.6f deg)\n",row.step,row.cl,CL_TARGET,a);flush(stdout)
end
"on_row of newton_cold_run with TRANS=en: the trips moved towards the e^N reading of the current wall pressure (see the key's note)."
function en_hold(k,f,row)
    TRANS=="en"||return
    k==EN_LEVEL[]||(EN_LEVEL[]=k;EN_LAST[]=-1)
    row.step>=EN_START||return
    last_=EN_SETTLE=="rest"&&k==length(LEVELS);rest=false
    if last_
        EN_SIDES[]===nothing&&(EN_SIDES[]=(EnStation(EN_TRIPS[][1],0.1),EnStation(EN_TRIPS[][2],0.1));EN_LAST[]=row.step)
        push!(EN_CL,(row.step,Float64(row.cl)));near=[c for (n,c) in EN_CL if n>=row.step-10]
        rest=row.step-EN_LAST[]>=12&&maximum(Tuple(row.six)[1:4]./EN_REF[][1:4])<=EN_REST&&maximum(near)-minimum(near)<=1e-5*abs(row.cl)
        rest||row.step-EN_LAST[]>=EN_PATIENCE||return
    else
        (EN_LAST[]<0||row.step-EN_LAST[]>=EN_EVERY)||return
    end
    EN_LAST[]=row.step;s=LAST_SOLVER[];nd=LAST_NODES[]
    w=wall_loads(M,s,nd.X,nd.Y);r=en_reading(w.x,w.y,w.cp;mach=C.mach,re=C.re,ncrit=NCRIT,tinf=C.temp)
    o=EN_TRIPS[]
    if last_
        u,l=EN_SIDES[];u.r=r.upper;l.r=r.lower;su,sl=u.s,l.s
        if rest;way=max(en_settle!(u,sl),en_settle!(l,su));else;for q in (u,l);q.s+=clamp(0.5*(q.r-q.s),-0.05,0.05);q.a=-Inf;q.b=Inf;end;way=max(abs(u.s-su),abs(l.s-sl));end
        @printf("  (e^N: %s after step %d: reading upper %.4f (%s) lower %.4f (%s); trips %.4f %.4f -> %.4f %.4f; CL %.6f)\n",rest ? "at rest" : "no rest",row.step,r.upper,r.how_upper,r.lower,r.how_lower,o...,u.s,l.s,row.cl);flush(stdout)
        way==0&&return;t=(u.s,l.s)
    else
        t=(o[1]+EN_RELAX*(r.upper-o[1]),o[2]+EN_RELAX*(r.lower-o[2]))
    end
    EN_TRIPS[]=t
    met=CMeshMetrics.build_metrics(nd.X,nd.Y,nd.NIW,nd.NIF;trip_upper=t[1],trip_lower=t[2],trip_side=:wall_order,scalar_type=Float64)
    copyto!(s.gammat,met.gammat)
    last_||@printf("  (e^N: level %d step %d: reading upper %.4f (%s) lower %.4f (%s); trips %.4f %.4f -> %.4f %.4f)\n",k,row.step,r.upper,r.how_upper,r.lower,r.how_lower,o...,t...);flush(stdout)
end
const OUT=joinpath(get(ENV,"TRANSONIC_RESULTS",joinpath(HERE,"results")),env("TAG",CASE*"_"*Dates.format(now(UTC),"yyyymmdd_HHMMSS")));mkpath(OUT)
include(joinpath(HERE,"flux_default.jl"));flux_default!(length(LEVELS))      # the app's face flux unless LUDWIG_KINETIC_FLUX names one
include(joinpath(REPO,"src","collision","lattice.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_gen.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_metrics.jl"))
include(joinpath(REPO,"src","compressible","cmesh_solver_ka.jl"))
const M=CMeshSolverKA
# NORMAL_SCALE=off (9 Dec 2026, opt-in; default on = the solver as it is; ledger section 133): the Mach-number scaling of the face-normal
# velocity jump of the flux variants roe_lowmach_shear and roe_lowmach_shear_entropy (`_lowmach_normal_face_states`, Thornber et al.) is
# replaced by the identity, which gives Roe's flux with the shear floor (and the entropy floor) on unscaled face states. No other variant
# calls that function. With roe_lowmach_shear this is the solver's roe_shear exactly (checked bit for bit before the first use).
const NORMAL_SCALE=env("NORMAL_SCALE","on")
NORMAL_SCALE in ("on","off")||error("NORMAL_SCALE must be on or off")
if NORMAL_SCALE=="off"
    get(ENV,"LUDWIG_KINETIC_FLUX","") in ("roe_lowmach_shear","roe_lowmach_shear_entropy")||error("NORMAL_SCALE=off acts only on roe_lowmach_shear and roe_lowmach_shear_entropy")
    Core.eval(parentmodule(M._lowmach_normal_face_states), :(@inline _lowmach_normal_face_states(l, r, drot, nx, ny) = (l, r)))
    println("normal velocity jump: not scaled (NORMAL_SCALE=off)");flush(stdout)
end
# SA_COMP (22 Nov 2026): the constant C5 of the compressibility correction of the Spalart-Allmaras model (SA-comp). Unset: the
# solver's rule for drivers, 3.5 from Mach 0.6 up and 0 below (user, 22 Nov 2026: the default for transonic SA runs), or the
# environment variable LUDWIG_SA_COMP when that is set. SA_COMP=0 gives the standard model. Recorded in the summary (sa_comp).
const SA_COMP=TURB=="sa" ? (haskey(ENV,"JOB_SA_COMP") ? num("SA_COMP",0.0) : M.newton_sa_comp_default(C.mach)) : 0.0
const KA=KernelAbstractions
include(joinpath(HERE,"wall_loads.jl"))

"Coordinate file of the TMR NACA 0012 (closed trailing edge), XFOIL order, written beside the results."
function naca0012_tmr_file()
    y(x)=0.594689181*(0.298222773*sqrt(x)-0.127125232*x-0.357907906*x^2+0.291984971*x^3-0.105174606*x^4)
    n=600;xs=[0.5*(1-cos(pi*k/n)) for k in 0:n]
    path=joinpath(OUT,"naca0012_tmr.dat")
    open(path,"w") do io
        println(io,"NACA0012_TMR_SHARP")
        for k in n:-1:0;@printf(io,"%.12f %.12f\n",xs[k+1],k==n ? 0.0 : y(xs[k+1]));end
        for k in 1:n;@printf(io,"%.12f %.12f\n",xs[k+1],k==n ? 0.0 : -y(xs[k+1]));end
    end
    path
end

function job_mesh()
    # MESH_NODES (9 Dec 2026, opt-in; ledger section 136): the nodes of a C-mesh not made by the generator (ext_mesh_k.jl out_nodes=...,
    # in the driver's order), used as they are; the generator's keys (NFOIL, NWAKE, NNORMAL, FAR, WAKE_ASPECT, YPLUS, SLIDE) are then not read
    # and the log's "marched mesh ... far" wording does not apply. dn1 reported = the first cell's height at a quarter of the lower surface.
    if !isempty(env("MESH_NODES",""))
        nd=deserialize(env("MESH_NODES",""));i=nd.NIW+nd.NIF÷4+1
        return (X=nd.X,Y=nd.Y,NIW=nd.NIW,NIF=nd.NIF,NI=nd.NI,NJ=nd.NJ),hypot(nd.X[i,2]-nd.X[i,1],nd.Y[i,2]-nd.Y[i,1])
    end
    dn1=YPLUS/(C.re*sqrt((.026*C.re^(-1/7))/2))
    af=CMeshGen.read_airfoil_dat(!isempty(FOIL_FILE) ? FOIL_FILE : C.foil===:naca0012_tmr ? naca0012_tmr_file() : joinpath(REFDIR,C.foil))
    # G1, CAP, G3 (19 Nov 2026, opt-in): the wall-normal law of the marched mesh (generator defaults 1.14, 0.004, 1.18 when unset)
    # SLIDE (9 Dec 2026, opt-in; ledger section 127): the generator's tangential sliding of the layers (default 0.3 when unset; 0 keeps the cross lines straight)
    lawkw=NamedTuple(Symbol(lowercase(k))=>parse(Float64,env(k,"")) for k in ("G1","CAP","G3","SLIDE") if !isempty(env(k,"")))
    lekw=NamedTuple()
    if isfinite(LE_DS)   # the generator's own nose reading (condition_airfoil's curvature within x/c 0.02 of the smallest x)
        cond=CMeshGen.condition_airfoil(af);ca=cond.airfoil;xm=minimum(ca.x)
        kle=maximum(abs(cond.curvature[k]) for k in eachindex(cond.curvature) if ca.x[k]<=xm+0.02)
        lekw=(le_ds_factor=LE_DS*max(kle,1.0),)
    end
    built=CMeshGen.marched_airfoil_mesh(af;n_foil=NFOIL,n_wake=NWAKE,n_normal=NNORMAL,dn1,alpha_deg=MESH_ALPHA,far=FAR,wake_aspect=WAKE_ASPECT,lawkw...,lekw...)
    isfinite(LE_DS)&&abs(built.info.le_ds-LE_DS)>1e-6*LE_DS&&error("LE_DS=$LE_DS: the generator drew a nose spacing of $(built.info.le_ds) (clamped to [8 dn1, 0.001] = [$(8dn1), 0.001], or a different nose reading)")
    m=built.mesh
    m.strip===nothing||error("blunt trailing edge: this driver is single-block; use drive_pair.jl")
    (X=m.X,Y=m.Y,NIW=m.NIW,NIF=m.NIF,NI=m.NI,NJ=m.NJ),dn1
end
# RECON_GRAD (7 Dec 2026, opt-in; default lsq = the solver as it is; ledger sections 122-123): central replaces the gradient weights of
# the reconstruction (the least-squares fit over the four face neighbours with weights 1/d^2) by the structured-mesh gradient
# g . (d_E - d_W) = q_E - q_W, g . (d_N - d_S) = q_N - q_S (exact for linear fields; same neighbours, ghosts and face offsets). The
# fit trades the contradiction between the north and south derivatives of a row-alternating mode against the along-flow component,
# which the east face of a flat cell receives multiplied by half its aspect ratio; this gradient has no such term.
const RECON_GRAD=env("RECON_GRAD","lsq")
RECON_GRAD in ("lsq","central","unweighted")||error("RECON_GRAD must be lsq, central or unweighted")
function central_gradient!(s)
    geo=M._AIRFOIL_MUSCL[s].geometry;W=geo.weights;D=geo.displacements;R=eltype(W)
    for j in axes(W,2),i in axes(W,1)
        ex=Float64(D[i,j,1,2])-Float64(D[i,j,1,1]);ey=Float64(D[i,j,2,2])-Float64(D[i,j,2,1])
        nx=Float64(D[i,j,1,4])-Float64(D[i,j,1,3]);ny=Float64(D[i,j,2,4])-Float64(D[i,j,2,3]);dt=ex*ny-ey*nx
        isfinite(dt)&&dt!=0||error("central_gradient!: degenerate stencil at cell ($i,$j)")
        for f in 1:4
            sg=isodd(f) ? -1.0 : 1.0
            W[i,j,1,f]=R(f<=2 ? sg*ny/dt : -sg*ey/dt);W[i,j,2,f]=R(f<=2 ? -sg*nx/dt : sg*ex/dt)
        end
        # exact for linear fields: the sum over the neighbours of weight times displacement is the identity
        m11=sum(Float64(W[i,j,1,f])*Float64(D[i,j,1,f]) for f in 1:4);m12=sum(Float64(W[i,j,1,f])*Float64(D[i,j,2,f]) for f in 1:4)
        m21=sum(Float64(W[i,j,2,f])*Float64(D[i,j,1,f]) for f in 1:4);m22=sum(Float64(W[i,j,2,f])*Float64(D[i,j,2,f]) for f in 1:4)
        max(abs(m11-1),abs(m12),abs(m21),abs(m22-1))<1e-8||error("central_gradient!: moment check failed at cell ($i,$j)")
    end
    println("reconstruction gradient: central (RECON_GRAD), ",size(W,1)," x ",size(W,2)," cells");flush(stdout)
end
# RECON_GRAD=unweighted (8 Dec 2026, opt-in; ledger section 124): the same least-squares fit over the same face neighbours with UNIT
# weights in place of 1/d^2 (g = (sum d d')^-1 sum d dq). A neighbour that the solver's own fit leaves out (both of its weights zero)
# stays out. Published as the robust form on thin cells (Mavriplis 2003; Shima et al. 2013; Diskin and Thomas 2011); in the scalar
# model of section 122 it has no eigenvalue with negative real part.
function unweighted_gradient!(s)
    geo=M._AIRFOIL_MUSCL[s].geometry;W=geo.weights;D=geo.displacements;R=eltype(W);nout=0
    for j in axes(W,2),i in axes(W,1)
        use=ntuple(f->!(W[i,j,1,f]==0&&W[i,j,2,f]==0),4);nout+=4-count(use)
        dx=ntuple(f->Float64(D[i,j,1,f]),4);dy=ntuple(f->Float64(D[i,j,2,f]),4)
        a11=sum(use[f] ? dx[f]*dx[f] : 0.0 for f in 1:4);a12=sum(use[f] ? dx[f]*dy[f] : 0.0 for f in 1:4);a22=sum(use[f] ? dy[f]*dy[f] : 0.0 for f in 1:4)
        dt=a11*a22-a12*a12
        isfinite(dt)&&dt>0||error("unweighted_gradient!: degenerate stencil at cell ($i,$j)")
        for f in 1:4
            W[i,j,1,f]=R(use[f] ? (a22*dx[f]-a12*dy[f])/dt : 0.0);W[i,j,2,f]=R(use[f] ? (a11*dy[f]-a12*dx[f])/dt : 0.0)
        end
        m11=sum(Float64(W[i,j,1,f])*dx[f] for f in 1:4);m12=sum(Float64(W[i,j,1,f])*dy[f] for f in 1:4)
        m21=sum(Float64(W[i,j,2,f])*dx[f] for f in 1:4);m22=sum(Float64(W[i,j,2,f])*dy[f] for f in 1:4)
        max(abs(m11-1),abs(m12),abs(m21),abs(m22-1))<1e-8||error("unweighted_gradient!: moment check failed at cell ($i,$j)")
    end
    println("reconstruction gradient: unweighted least squares (RECON_GRAD), ",size(W,1)," x ",size(W,2)," cells; neighbours left out as in the solver's fit: ",nout);flush(stdout)
end
function job_solver(nd)
    T=Float64
    met=TRANS=="en" ? CMeshMetrics.build_metrics(nd.X,nd.Y,nd.NIW,nd.NIF;trip_upper=EN_TRIPS[][1],trip_lower=EN_TRIPS[][2],trip_side=:wall_order,scalar_type=T) :
        (TRIPU>0||TRIPL>0) ? CMeshMetrics.build_metrics(nd.X,nd.Y,nd.NIW,nd.NIF;trip_upper=TRIPU,trip_lower=TRIPL,trip_side=:wall_order,scalar_type=T) :
                   CMeshMetrics.build_metrics(nd.X,nd.Y,nd.NIW,nd.NIF;trip_upper=TRIP0,trip_lower=TRIP0,trip_side=:y_sign,scalar_type=T)
    cx,cy,cz,qw,_,_=build_d3q39_static(T)
    s=M.build_sol_ka(KA.CPU(),met;drot=T(2),cxv=cx,cyv=cy,czv=cz,wv=qw,scalar_type=T)
    s.wall_flux=true;s.fullvisc=Int32(1)
    if LIMITER=="unlimited"
        M.set_airfoil_muscl_ka!(s,nd.X,nd.Y;limiter=:venkat);M.newton_unlimited_reconstruction!(s)
    else
        M.set_airfoil_muscl_ka!(s,nd.X,nd.Y;limiter=Symbol(LIMITER),smooth_coefficient=KAPPA)
    end
    RECON_GRAD=="central"&&central_gradient!(s);RECON_GRAD=="unweighted"&&unweighted_gradient!(s)
    M.set_freestream_ka!(s,C.mach,C.alpha);s.nu_lam=hypot(s.uxi,s.uyi)/C.re
    C.viscosity===:sutherland ? M.set_air_sutherland_ka!(s,C.temp) : M.set_air_constant_dynamic_ka!(s)
    M.set_sst_ka!(s;tu_inf=TU,mu_t_ratio=MUT);M.applyBC_ka!(s,Int32(2));M.prepare_dt_ka!(s,.45f0)
    # TURB=sa (19 Nov 2026): the Spalart-Allmaras model of the Newton march, free-stream nu-tilde = SA_RATIO nu (TMR: 3)
    TURB=="sa" ? M.set_newton_sa!(s;nut_ratio=SA_RATIO,cb2=SA_CB2,comp=SA_COMP) : M.sst_step_ka!(s;corrected_wall_metric=WALLMETRIC)
    TRANS=="aft"&&M.set_newton_aft!(s,nd.X,nd.Y;ncrit=NCRIT,variant=Symbol("aft"*AFT_VARIANT),fcrit_width=AFT_FCRITW,onset_width=AFT_ONSETW,h12_width=AFT_H12W,dmax=AFT_DMAX,dprod=AFT_DPROD,omega_eps=AFT_OMEGAEPS,c1=AFT_C1,AFT_KW...)
    SAVE_LEVELS&&push!(LEVEL_SOLVERS,(nd,s))
    LAST_SOLVER[]=s;LAST_NODES[]=nd
    TRANS=="en"&&EN_SETTLE=="rest"&&(EN_REF[]=collect(Float64,M.steady_airfoil_diagnostics_ka(s;corrected_wall_metric=true).flow_l2))
    s
end
# SAVE_LEVELS=1 (19 Nov 2026, opt-in; default off, nothing else changes): after the run, each level's final state is also
# written on its own coarsened mesh to level_L<f>.jls (nodes and the full arrays with ghosts), for floor_where.jl.
const SAVE_LEVELS=env("SAVE_LEVELS","0")=="1";const LEVEL_SOLVERS=Any[]
function save_levels()
    for (nd,s) in LEVEL_SOLVERS
        f=(NFOIL+2NWAKE)÷nd.NI                          # coarsening of this level against the full mesh
        serialize(joinpath(OUT,"level_L$(f).jls"),(;nodes=nd,g=s.g,gam_vortex=Float64(s.gam),
            fields=Dict(string(n)=>Array(getproperty(s,n)) for n in (:rho,:ux,:uy,:T,:tk,:tom,:nut))))
    end
end

function job()
    t=time();nodes,dn1=job_mesh();tmesh=time()-t
    @printf("%s: M %.3f, alpha %.2f deg, Re %.3g, trips %.2f c, %s viscosity; marched mesh %d x %d = %d cells, far %.0f c, dn1 %.2e (%.1f s); limiter %s kappa %.3g\n",
        C.label,C.mach,C.alpha,C.re,C.trip,C.viscosity,nodes.NI,nodes.NJ,nodes.NI*nodes.NJ,FAR,dn1,tmesh,LIMITER,KAPPA);flush(stdout)
    serialize(joinpath(OUT,"mesh_nodes.jls"),nodes)
    nl=length(LEVELS);pick(t)=ntuple(k->t[k+length(t)-nl],nl)       # the settings of the last nl levels
    r=M.newton_cold_run(nodes,job_solver;levels=LEVELS,outdir=OUT,cflmax=ntuple(_->CFLMAX,nl),lintol=LINTOL,maxit=MAXIT,blocks=BLOCKS,delta=DELTA,growth=GROWTH,
        load_tol=pick(LOAD_TOLS),window=ntuple(_->20,nl),nsteps=pick(NSTEPS),every=2,vortex_relax=VORTEX,res_tol=RES_TOL,
        on_row=TRANS=="en" ? ((k,f,row)->(cl_hold(k,f,row);en_hold(k,f,row))) : isfinite(CL_TARGET) ? cl_hold : isempty(ALPHA_RAMP) ? nothing : alpha_ramp)
    SAVE_LEVELS&&save_levels()
    s=r.s;g=s.g
    interior(a)=Array(a)[g+1:g+s.NI,g+1:g+s.NJ]
    rho=interior(s.rho);u=interior(s.ux);v=interior(s.uy);temp=interior(s.T)
    cs2=Float64(M._gas_cs2(Float64));pressure=cs2.*rho.*temp
    uinf2=s.uxi^2+s.uyi^2;qinf=.5*s.rho_inf*uinf2;pinf=cs2*s.rho_inf*s.T_inf;gam=1+cs2/Float64(s.eint)
    ndo=LEVELS[end]==1 ? nodes : M.newton_coarsen_nodes(nodes,LEVELS[end])   # outputs on the last level run (LEVELS ending in 1: the full mesh, as before)
    vtk_grid(joinpath(OUT,"flow_fields"),ndo.X,ndo.Y) do vtk
        vtk["density",VTKCellData()]=rho;vtk["u",VTKCellData()]=u;vtk["v",VTKCellData()]=v
        vtk["temperature",VTKCellData()]=temp;vtk["pressure",VTKCellData()]=pressure
        vtk["Cp",VTKCellData()]=(pressure.-pinf)./qinf
        vtk["Mach",VTKCellData()]=hypot.(u,v)./sqrt.(gam.*cs2.*temp)
        vtk["eddy_viscosity_ratio",VTKCellData()]=interior(s.nut)./s.nu_lam
    end
    # Surface pressure and skin friction with the solver's own wall arithmetic (wall_loads.jl); the friction is
    # written positive for flow toward the trailing edge on either surface.
    w=wall_loads(M,s,ndo.X,ndo.Y);ile=argmin(w.x)
    open(joinpath(OUT,"surface.csv"),"w") do io
        println(io,"x,y,cp,cf,yplus,surface")
        for k in eachindex(w.x)
            println(io,join((w.x[k],w.y[k],w.cp[k],w.cf[k]*(k<=ile ? -1 : 1),w.yplus[k],k<=ile ? "lower" : "upper"),','))
        end
    end
    serialize(joinpath(OUT,"final_state.jls"),(;conditions=isfinite(CL_TARGET) ? (Mach=C.mach,Re=C.re,alpha=C.alpha,alpha_flow=ALPHA_FLOW[],cl_target=CL_TARGET) :
                                             !isempty(ALPHA_RAMP) ? (Mach=C.mach,Re=C.re,alpha=C.alpha,alpha_flow=ALPHA_FLOW[]) :
                                                                           (Mach=C.mach,Re=C.re,alpha=C.alpha),gam_vortex=Float64(s.gam),
        fields=merge(Dict(string(n)=>Array(getproperty(s,n)) for n in (:rho,:ux,:uy,:T,:tk,:tom,:nut)),
                     TRANS=="aft" ? Dict("aft_n"=>Array(M._NEWTON_AFT[s].n),"aft_g"=>Array(M._NEWTON_AFT[s].g)) : Dict{String,Any}())))
    sm=r.summary
    if TRANS=="en"
        r_=en_reading(w.x,w.y,w.cp;mach=C.mach,re=C.re,ncrit=NCRIT,tinf=C.temp);t_=EN_TRIPS[]
        sm["transition"]=Dict("model"=>(EN_RULE=="low" ? "en_rans_low" : "en_rans"),"ncrit"=>NCRIT,"relax"=>EN_RELAX,"every"=>EN_EVERY,"settle"=>EN_SETTLE,"trip_upper"=>t_[1],"trip_lower"=>t_[2],
                              "reading_upper"=>r_.upper,"reading_lower"=>r_.lower,"how_upper"=>r_.how_upper,"how_lower"=>r_.how_lower)
        @printf("TRANSITION (e^N on the RANS pressure, Ncrit %.2f): trips upper %.4f lower %.4f; reading of the final state %.4f (%s) %.4f (%s)\n",
            NCRIT,t_[1],t_[2],r_.upper,r_.how_upper,r_.lower,r_.how_lower)
    end
    if TRANS=="aft"
        tr=M.newton_aft_transition(s,ndo.X,ndo.Y);res=M.newton_aft_equation_l2(s)
        sm["transition"]=Dict("model"=>"aft"*AFT_VARIANT,"ncrit"=>NCRIT,"fcrit_width"=>AFT_FCRITW,"onset_width"=>AFT_ONSETW,"h12_width"=>AFT_H12W,"dmax"=>AFT_DMAX,"dprod"=>AFT_DPROD,"omega_eps"=>AFT_OMEGAEPS,"c1"=>AFT_C1,"x_upper_index"=>tr.x_upper_index,"x_lower_index"=>tr.x_lower_index,
                              "x_upper_nut"=>tr.x_upper_nut,"x_lower_nut"=>tr.x_lower_nut,"residual_n"=>res.n,"residual_g"=>res.g)
        # W1.14 a3: the AFT-S and route (a) settings as the registered model holds them, so that the Newton side reads them from the job
        st_=M._NEWTON_AFT[s]
        merge!(sm["transition"],Dict("smooth"=>st_.smooth==1 ? "ks" : "none","f_smooth"=>st_.f_smooth,"p_ks"=>st_.p_ks,"h12max"=>st_.h12max,
                                     "lt_upper"=>st_.lt[1],"lt_lower"=>st_.lt[2],"lt_eps"=>st_.lt[3]))
        if M.newton_aft_lt_on(s)
            P_=M.newton_aft_phi(s)
            @printf("ROUTE (a): L_t upper %s lower %s (chords), e %s; phi over the cells with L_t > 0: %.6e to %.6e\n",repr(st_.lt[1]),repr(st_.lt[2]),repr(st_.lt[3]),P_.phi_min_lt,P_.phi_max_lt)
        end
        open(joinpath(OUT,"transition.csv"),"w") do io
            println(io,"x,turbulence_index,nut_ratio_max,surface")
            for k in eachindex(tr.xw);println(io,join((tr.xw[k],tr.turbulence_index[k],tr.nut_ratio_max[k],k<=tr.ile ? "lower" : "upper"),","));end
        end
        @printf("TRANSITION (%s, Ncrit %.2f): upper x/c %.4f (turbulence index) %.4f (nu_t/nu); lower %.4f, %.4f; residuals n %.2e g %.2e\n",
            "aft"*AFT_VARIANT,NCRIT,tr.x_upper_index,tr.x_upper_nut,tr.x_lower_index,tr.x_lower_nut,res.n,res.g)
    end
    sm["job_total_seconds"]=time()-JOB_START;sm["fresh_mesh_seconds"]=tmesh
    sm["case"]=CASE;sm["label"]=C.label
    sm["conditions"]=Dict("foil"=>string(C.foil),"foil_file"=>FOIL_FILE,"Mach"=>C.mach,"Re"=>C.re,"alpha_deg"=>C.alpha,"trip"=>C.trip,"trip_upper"=>(TRANS=="en" ? EN_TRIPS[][1] : TRIPU),"trip_lower"=>(TRANS=="en" ? EN_TRIPS[][2] : TRIPL),"production_ramp_station"=>(C.trip>0 ? C.trip : TRIP0),"viscosity"=>string(C.viscosity),
                          "cells"=>nodes.NI*nodes.NJ,"NI"=>nodes.NI,"NJ"=>nodes.NJ,"far_chords"=>FAR,"dn1"=>dn1)
    isempty(ALPHA_RAMP)||(sm["conditions"]["alpha_flow_deg"]=ALPHA_FLOW[];sm["conditions"]["alpha_ramp"]=env("ALPHA_RAMP",""))
MESH_ALPHA==C.alpha||(sm["conditions"]["mesh_alpha_deg"]=MESH_ALPHA)
isfinite(CL_TARGET)&&(sm["conditions"]["alpha_flow_deg"]=ALPHA_FLOW[];sm["conditions"]["cl_target"]=CL_TARGET)
    isfinite(LE_DS)&&(sm["conditions"]["le_ds"]=LE_DS)
    sm["settings"]=Dict("limiter"=>LIMITER,"kappa"=>Float64(KAPPA),"cflmax"=>CFLMAX,"lintol"=>LINTOL,"vortex_relax"=>VORTEX,"growth"=>GROWTH,
                        "wake_aspect"=>WAKE_ASPECT,"tu_inf"=>TU,"mu_t_ratio"=>MUT,"load_tols"=>collect(LOAD_TOLS),"nsteps"=>collect(NSTEPS),
                        "turbulence"=>TURB,"transition"=>TRANS,"sa_ratio"=>SA_RATIO,"sa_cb2"=>string(SA_CB2),"sa_comp"=>SA_COMP,"sst_a1"=>CMeshSolverKA.SST_A1_F64,"sst_separation"=>collect(CMeshSolverKA.SST_SEPARATION))
    merge!(sm["settings"],flux_record(M))
    sm["vortex_circulation"]=Float64(s.gam);sm["gas_cs2"]=cs2;sm["threads"]=Threads.nthreads()
    # W1.14 a3 (A3_TEXT T1, T19): the md5 of final_state.jls (written above), the tree's archived commit and the run's JOB_ keys
    sm["final_state_md5"]=md5file(joinpath(OUT,"final_state.jls"));sm["tree_commit"]=get(ENV,"JOB_TREE_COMMIT","unset");sm["tree_root"]=REPO
    sm["job_keys"]=Dict{String,Any}(k=>ENV[k] for k in keys(ENV) if startswith(k,"JOB_"))
    sm["wall"]=Dict("CD_pressure"=>w.cd_pressure,"CD_friction"=>w.cd_friction,"CL_pressure"=>w.cl_pressure,"CL_friction"=>w.cl_friction,
                    "yplus_median"=>median(w.yplus),"yplus_max"=>maximum(w.yplus))
    open(io->TOML.print(io,sm;sorted=true),joinpath(OUT,"summary.toml"),"w")
    @printf("JOB DONE: total %.1fs  CL=%.6f CD=%.6f  six/cold=%s mass=%.1e\n",sm["job_total_seconds"],sm["final_CL"],sm["final_CD"],
        string(round.(sm["final_six_over_cold"];sigdigits=3)),sm["final_mass_imbalance"])
    for l in sm["levels"];@printf("  level 1/%d: %d cells, %d steps, CL %.6f CD %.6f, loads stable %s, %.0f s\n",l["coarsening"],l["cells"],l["steps"],l["CL"],l["CD"],l["loads_stable"],l["seconds"]);end
    println("OUT ",OUT)
end
job()
