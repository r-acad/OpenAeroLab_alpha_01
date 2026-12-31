# One-off tool (private): writes the public, opt-in form of the density-based Newton prototype (proto/*.jl) into
# <repo>/src/compressible as three files named cmesh_steady_newton_*.jl. Mechanical: the prototype's code with its
# `lab` names replaced by `newton` names, the diagnostic stand-ins (sparse-LU SST solve, the LU-based march, the central
# finite-difference product) left out, and public headers. Usage: julia promote_public.jl
const LAB=@__DIR__
const DST=normpath(joinpath(LAB,"..","..","..","01_PUBLIC_PROJECT_REPOSITORY","src","compressible"))
src(f)=split(replace(read(joinpath(LAB,"proto",f),String),"﻿"=>"","\r\n"=>"\n"),'\n')
"Drop the leading comment block of a prototype file."
body(lines)=lines[findfirst(l->!startswith(l,"#")&&!isempty(strip(l)),lines):end]
"Remove the block that starts at the first line with `prefix` and ends at the next top-level `end`."
function drop(lines,prefix)
    a=findfirst(l->startswith(l,prefix),lines);a===nothing&&error("not found: $prefix")
    b=a+findfirst(==("end"),lines[a+1:end])
    vcat(lines[1:a-1],lines[b+1:end])
end
"Keep only the block that starts with `prefix` (to its top-level `end`)."
function keep(lines,prefix)
    a=findfirst(l->startswith(l,prefix),lines);b=a+findfirst(==("end"),lines[a+1:end]);lines[a:b]
end
function rename(s)
    s=replace(s,"lab_flow_newton!"=>"lab_flow_step!")
    for (a,b) in (r"_k_lab_"=>"_k_newton_",r"_LAB_"=>"_NEWTON_",r"\bLAB_"=>"NEWTON_",r"_Lab(?=[A-Z])"=>"_Newton",
                  r"\bLab(?=[A-Z])"=>"Newton",r"_lab_"=>"_newton_",r"\blab_"=>"newton_")
        s=replace(s,a=>b)
    end
    s
end
emit(name,head,parts)=(text=rename(join(vcat(head,[join(p,"\n") for p in parts]),"\n"));
    occursin(r"lab_|Lab[A-Z]|LAB_|Prototype \(private\)",text)&&error("left-over prototype name in $name");
    write(joinpath(DST,name),rstrip(text)*"\n");println("wrote ",name,": ",count(==('\n'),text)+1," lines"))

flow=body(src("flowlin.jl"))
kry=drop(body(src("krylov.jl")),"\"Central finite-difference action")
fwd=keep(src("march.jl"),"function lab_fd_jv_fwd!")
emit("cmesh_steady_newton_linear_ka.jl",
["# Linear algebra of the pseudo-transient Newton-Krylov airfoil march (cmesh_steady_newton_ka.jl). Experimental and",
 "# opt-in: nothing here is called by the default solver paths. Included into module CMeshSolverKA.",
 "#",
 "# Contents: the local pseudo-time diagonal and the assembled 5-point 4x4 block operator (the matrix of the kinetic",
 "# block workspace); a right-preconditioned restarted GMRES on flat host vectors; the forward finite-difference",
 "# product of the true residual's Jacobian; alternating zebra block-line relaxation (wall-normal lines continued",
 "# through the wake cut, then streamwise lines); a Galerkin agglomerated coarse operator solved by sparse LU; and",
 "# first-order Roe convection blocks for the preconditioner matrix.",
 "# The line and face loops are KernelAbstractions kernels; GMRES, the coarse solve and the packing are host code,",
 "# so the march is a CPU method until those parts have device forms.",""],
[flow,["","# ---- right-preconditioned GMRES -------------------------------------------------------------------------"],kry,
 ["","# ---- Jacobian action ------------------------------------------------------------------------------------",
  "\"Forward finite-difference action of (d0 + dR/dU) on a conservative direction; `base` is the residual at the backed-up state.\""],fwd,
 ["","# ---- block-line relaxation ------------------------------------------------------------------------------"],body(src("linesolve.jl")),
 ["","# ---- two-level cycle ------------------------------------------------------------------------------------"],body(src("twogrid.jl")),
 ["","# ---- first-order Roe blocks -----------------------------------------------------------------------------"],body(src("roeblocks.jl"))])

sst=drop(body(src("sst_implicit.jl")),"\"One implicit SST step with local pseudo-time diagonal")
emit("cmesh_steady_newton_sst_ka.jl",
["# Implicit SST k-omega step of the Newton-Krylov airfoil march (cmesh_steady_newton_ka.jl). Experimental and opt-in:",
 "# nothing here is called by the default solver paths. Included into module CMeshSolverKA.",
 "#",
 "# Backward Euler with a local pseudo-time diagonal on the same discrete equations as the explicit sweep",
 "# (_k_sst_sweep!, plain SST branch, orthogonal diffusion): at a fixed point the public raw residual is zero.",
 "# Destruction is implicit, production explicit, advection upwind and diffusion an M-matrix, so k and omega stay",
 "# positive. Wall omega is prescribed in the first two rows. The two scalar systems are solved by GMRES with",
 "# alternating zebra line relaxation; the eddy viscosity is then algebraic.",""],
[sst,["","# ---- scalar line solver ---------------------------------------------------------------------------------"],body(src("sst_lines.jl"))])

rans=body(src("rans.jl"))
rans=replace.(rans,"        sst_solver=:lines,sst_tol=1e-3,kwargs...)"=>"        sst_tol=1e-3,kwargs...)")
i=findfirst(l->occursin("t=sst_solver===:lines ?",l),rans)
rans=vcat(rans[1:i-1],["        t=lab_sst_implicit_lines!(s,m.sst,m.scalar,m.invdt;relax=sst_relax,nut_relax,tol=sst_tol)"],rans[i+2:end])
drive=replace.(replace.(body(src("drive.jl")),"M."=>""),"@printf"=>"Printf.@printf")
emit("cmesh_steady_newton_ka.jl",
["# Pseudo-transient Newton-Krylov march for the steady 2D airfoil (single-block C or A+ mesh, plain SST).",
 "# EXPERIMENTAL AND OPT-IN: no default solver path, worker or app setting calls it; the explicit and the existing",
 "# implicit methods are unchanged. Included into module CMeshSolverKA.",
 "#",
 "# One coupled iteration (newton_rans_step!):",
 "#   1. flow: a Newton step on the true residual (second-order kinetic flux, full viscous terms) at a local",
 "#      pseudo-time step of CFL m.cfl, the Jacobian applied by forward finite differences, GMRES to a loose",
 "#      tolerance, a physical step limit (a fraction of density and energy), no residual-norm line search;",
 "#      preconditioner: a two-level cycle on the assembled first-order block matrix, rebuilt when the CFL changes",
 "#      or every `lag` steps (cmesh_steady_newton_linear_ka.jl);",
 "#   2. turbulence: one implicit SST step at the same local pseudo-time (cmesh_steady_newton_sst_ka.jl).",
 "# newton_rans_march! ramps the CFL geometrically, applies reduced-rank extrapolation once the ramp is over and",
 "# stops when CL and CD have settled. newton_cold_run adds mesh sequencing by node skipping.",
 "#",
 "# REQUIREMENTS AND LIMITS. Float64 state on the CPU (GMRES and the coarse solve are host code). The MUSCL",
 "# limiter must be smooth: the cell-size-scaled Venkatakrishnan constant acts as a hard switch and makes the",
 "# linearisation useless, so subsonic cases run with newton_unlimited_reconstruction!(s); transonic cases need a",
 "# limiter that this file does not provide. Development results only: not validated against reference data.",
 "import Printf",
 "include(joinpath(@__DIR__, \"cmesh_steady_newton_linear_ka.jl\"))",
 "include(joinpath(@__DIR__, \"cmesh_steady_newton_sst_ka.jl\"))","",
 "\"Make the airfoil MUSCL reconstruction effectively unlimited (Venkatakrishnan smoothing coefficient `kappa`); subsonic flow only.\"",
 "function newton_unlimited_reconstruction!(s::KSol;kappa=1000)",
 "    w=_AIRFOIL_MUSCL[s]",
 "    _AIRFOIL_MUSCL[s]=AirfoilMUSCLWorkspace(w.geometry,w.states,w.theta,w.status,w.limiter,Float32(kappa),w.previous_recon)",
 "    s",
 "end",""],
[rans[findfirst(l->startswith(l,"mutable struct"),rans):end],
 ["","# ---- reduced-rank extrapolation -------------------------------------------------------------------------"],body(src("accel.jl")),
 ["","# ---- mesh sequencing ------------------------------------------------------------------------------------",
  "# A coarse level keeps every f-th node of the fine mesh (NI, NJ, NIW, NIF divisible by f); a settled coarse state is",
  "# interpolated to the next finer level as its initial guess. Host code, once per level."],body(src("sequencing.jl")),
 ["","# ---- cold start: sequencing and the march on each level -------------------------------------------------",
  "# `nodes` = (X, Y, NIW, NIF, NI, NJ) of the fine mesh; `make_solver(nodes)` returns a prepared KSol for a level."],drive])
