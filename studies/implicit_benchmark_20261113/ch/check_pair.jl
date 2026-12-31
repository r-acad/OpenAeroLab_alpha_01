# Light checks of the two-block Newton prototype (pair_newton.jl).
#   julia --startup-file=no --threads=16 --project=<repo>/src check_pair.jl [steps on the coarse level, default 30]
include(joinpath(@__DIR__,"ch_common.jl"))
nsteps=length(ARGS)>=1 ? parse(Int,ARGS[1]) : 30

# 1. The pair's SST coefficient kernel against the public one on a sharp single block (no interface: must agree).
C=CASES["case9"];nd=M.newton_coarsen_nodes(case_mesh(C),4);s=case_solver(C,(X=nd.X,Y=nd.Y,NIW=nd.NIW,NIF=nd.NIF))
M._newton_sst_bc!(s);a=M.newton_sst_init(s);b=M.newton_sst_init(s)
M._k_newton_sst_coeffs!(s.backend)(a.akW,a.akE,a.akS,a.akN,a.awW,a.awE,a.awS,a.awN,a.dk,a.sk,a.dw,a.sw,a.sf2,
    s.tk,s.tom,s.nut,s.rho,s.T,s.ux,s.uy,s.xc,s.yc,s.Six,s.Siy,s.Sjx,s.Sjy,s.vol,s.wdist,s.gammat,
    s.nu_lam,s.rho_inf,s.suth,s.air_sutherland,Int32(s.NI),Int32(s.NJ),Int32(s.NIW),Int32(s.NIF),Int32(s.g),Int32(1);ndrange=(s.NI,s.NJ))
M.newton_pair_sst_coeffs!(s,b,M._newton_pair_sst_geo(s))
worst=maximum(maximum(abs,getfield(a,n).-getfield(b,n))/max(maximum(abs,getfield(a,n)),1e-300) for n in fieldnames(typeof(a)))
@printf("1. SST coefficients, pair kernel against public kernel on a sharp block: largest relative difference %.2e %s\n",worst,worst<1e-12 ? "OK" : "DIFFERENT")

# 2. Build the pair on the coarsest level of OAT15A.
C=CASES["oat15a_2.5"];nodes=case_mesh(C);f=4
cn=M.newton_coarsen_nodes((X=nodes.X,Y=nodes.Y,NIW=nodes.NIW,NIF=nodes.NIF,NI=nodes.NI,NJ=nodes.NJ),f)
st=nodes.strip;hn=M.newton_pair_strip_nodes((X=st.X[1:f:end,1:f:end],Y=st.Y[1:f:end,1:f:end],NI=st.NI÷f,NJ=st.NJ÷f))
c=case_solver(C,cn);h=case_solver(C,hn;trip=-1.0)
@printf("2. strip block: %d x %d, wall distance %.3g .. %.3g, intermittency min %.2f\n",h.NI,h.NJ,minimum(h.wdist),maximum(h.wdist),minimum(h.gammat))
p=M.newton_pair_build(c,h,cn,hn);m=M.newton_pair_init(p;cfl=5.,agg=(1,1))
println("   pair built: interface signs ",p.sign,", interface centre distance ",extrema(p.dist))
M.newton_pair_residual!(p)
cons=maximum(abs(c.Fj_r[ic,1]-p.sign[side]*h.Fi_r[side==1 ? p.NS+1 : 1,k]) for k in 1:p.NW,side in 1:2 for (ic,ih) in (M._newton_pair_cells(p,k,side),))
six=M.newton_pair_six(p,m)
println("   cold six residuals ",round.(six;sigdigits=4),"; interface mass flux mismatch between the blocks ",cons,"; loads ",M.newton_pair_loads(p))
all(isfinite,six)||error("non-finite residual")

# 3. Linear algebra: the Jacobian product against a finite difference with another step; GMRES on the first step.
r=M.newton_pair_flow_step!(p,m;lintol=0.3,maxit=60)
@printf("3. first flow step: GMRES iterations %d, linear residual %.3f, step fraction %.2f, physical %s\n",r.its,r.lin,r.alpha,r.ok)

# 4. A short march on the coarse level.
res=M.newton_pair_march!(p,m;nsteps,cflmax=1e3,every=5,lintol=0.3,maxit=60,rre=(3,8),vortex_relax=0.3,ref=six,label="L4 ")
println("4. march: ",res)
