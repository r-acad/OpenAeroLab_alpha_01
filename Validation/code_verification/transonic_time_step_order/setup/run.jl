# run.jl <output folder> : order of accuracy in time of the transonic solver's implicit march on a small airfoil; two threads, minutes, no graphics card
#   julia --startup-file=no --threads=2 --project=src Validation/code_verification/transonic_time_step_order/setup/run.jl my_results        from the repository's folder
# A settled flow at 4 degrees is turned by 2 degrees at one blow and followed for one chord time at 6 degrees with five time steps, each half the one before. Written: lift and drag at every step,
# the distance between neighbouring time steps; one step of infinite length beside a steady step; a run cut in two beside the same run in one piece.
foreach(k -> delete!(ENV, k), ("LUDWIG_SST_VARIANT", "LUDWIG_SST_A1")); ENV["LUDWIG_KINETIC_FLUX"] = "lowmach_shear"; ENV["LUDWIG_KINETIC_SHEAR_FLOOR"] = "0.15"; ENV["LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS"] = ""        # the face flux of Airfoil Lab
using KernelAbstractions, StaticArrays, LinearAlgebra, TOML, SHA, Dates, Serialization, Printf
const LBM_F = Float32; const ROOT = normpath(joinpath(@__DIR__, "..", "..", "..", "..")); const OUT = mkpath(abspath(ARGS[1]))
foreach(f -> include(joinpath(ROOT, "src", f)), (joinpath("collision", "lattice.jl"), joinpath("cmesh", "cmesh_gen.jl"), joinpath("cmesh", "cmesh_metrics.jl"), joinpath("compressible", "cmesh_solver_ka.jl"))); const M = CMeshSolverKA
const ND = let xs = [0.5*(1 - cospi(k/24)) for k in 0:24]
    yt(x) = x == 1.0 ? 0.0 : 5*0.12*(0.2969*sqrt(x) - 0.126x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4); foil = CMeshGen.AirfoilPts(vcat(reverse(xs), xs[2:end]), vcat(-reverse(yt.(xs)), yt.(xs[2:end])))
    m = CMeshGen.generate_cmesh(foil; n_foil=48, n_wake=12, n_normal=20, dn1=0.003, growth_max=1.8, R_ff=20.0, L_wake=20.0, smooth_iters=60, bl_freeze=5); (X=m.X, Y=m.Y, NIW=m.NIW, NIF=m.NIF, NI=m.NI, NJ=m.NJ)
end
function fresh(alpha)        # Mach 0.3, Re 100,000, SST, double precision
    T = Float64; met = CMeshMetrics.build_metrics(ND.X, ND.Y, ND.NIW, ND.NIF; trip_upper=0.0, trip_lower=0.0, scalar_type=T); cx, cy, cz, w, _, _ = build_d3q39_static(T)
    s = M.build_sol_ka(KernelAbstractions.CPU(), met; drot=T(2), cxv=cx, cyv=cy, czv=cz, wv=w, scalar_type=T); s.wall_flux = true; s.fullvisc = Int32(1)
    M.set_airfoil_muscl_ka!(s, ND.X, ND.Y; limiter=:venkat, smooth_coefficient=0.05f0); M.newton_unlimited_reconstruction!(s); M.set_freestream_ka!(s, 0.3, alpha); s.nu_lam = hypot(s.uxi, s.uyi)/1e5
    M.set_sst_ka!(s); M.applyBC_ka!(s, Int32(2)); M.prepare_dt_ka!(s, 0.45f0); M.sst_step_ka!(s; corrected_wall_metric=true); s
end
const KW = (blocks=:roe, delta=0.3, lintol=0.05, maxit=60); fields(s) = (s.rho, s.ux, s.uy, s.T, s.tk, s.tom); state(s) = [copy(Array(f)) for f in fields(s)]
start(s) = M.newton_rans_init(s; cfl=50.0, agg=(4, 4))
const S4 = let s = fresh(4.0); m = M.newton_rans_init(s; cfl=5.0, agg=(4, 4)); M.newton_rans_march!(s, m; nsteps=80, cflmax=1e3, growth=1.5, every=10, quiet=true, rre=(3, 8), load_tol=1e-9, window=10, KW...); state(s); end
function turned(alpha; by=alpha - 4.0)        # the settled flow of 4 degrees, turned, in a stream at alpha
    s = fresh(alpha); foreach((f, v) -> copyto!(f, v), fields(s), S4); cs, sn = cosd(by), sind(by); u = copy(s.ux); v = copy(s.uy); @. s.ux = cs*u - sn*v; @. s.uy = sn*u + cs*v; M.applyBC_ka!(s, Int32(2)); M._newton_sst_bc!(s); s
end
apart(a, b) = maximum(maximum(abs.(x .- y) ./ max.(abs.(x), 1e-12)) for (x, y) in zip(a, b))
inner(s, f) = Array(f)[s.g+1:s.g+s.NI, s.g+1:s.g+s.NJ]; rms(x, y) = sqrt(sum(abs2, x .- y)/length(x))
# one step of infinite length against one steady step, and a run in two halves against the same run in one piece
a = turned(6.0; by=0.0); ma = start(a); b = turned(6.0; by=0.0); mb = start(b); tm = M.newton_time_init(b; dt=1e30); M.newton_rans_step!(a, ma; KW...); M.newton_rans_step!(b, mb; dual=tm, KW...); infinite = apart(state(a), state(b))
short = (quiet=true, cfl=1e4, inner_max=10, inner_tol=1e-6); file = joinpath(mktempdir(), "restart.jls")
a = turned(6.0; by=0.0); ma = start(a); ta = M.newton_time_init(a; dt=0.1); M.newton_time_march!(a, ma, ta; nsteps=6, short..., KW...)
b = turned(6.0; by=0.0); mb = start(b); tb = M.newton_time_init(b; dt=0.1); M.newton_time_march!(b, mb, tb; nsteps=3, short..., checkpoint=file, KW...)
c = fresh(6.0); tc = M.newton_time_load!(file, c); mc = start(c); M.newton_time_march!(c, mc, tc; nsteps=3, short..., KW...); cut = count(((x, y),) -> x != y, zip(reduce(vcat, vec.(state(a))), reduce(vcat, vec.(state(c)))))
open(joinpath(OUT, "checks.csv"), "w") do o
    println(o, "# 1: largest relative difference between a time step of 1e30 chord times and a steady step, all cells and quantities\n# 2: number of values that differ between 6 steps in one piece and 3 + 3 steps with a file in between, of $(sum(length, state(a)))\ncheck,value"); @printf(o, "1,%.3e\n2,%d\n", infinite, cut)
end
# the same turn of 2 degrees with five time steps: 1, right from the blow; 2, from two chord times later, when the sound of the blow has left and the flow changes smoothly
const DT = [0.1, 0.05, 0.025, 0.0125, 0.00625]
const LATER = let s = turned(6.0); m = start(s); tm = M.newton_time_init(s; dt=0.0125); r = M.newton_time_march!(s, m, tm; nsteps=160, quiet=true, cfl=1e4, inner_max=40, inner_tol=1e-8, inner_abs=1e-13, KW...); all(x -> x.ok, r.records) || error("the start of part 2 did not close"); state(s); end
function later(); s = fresh(6.0); foreach((f, v) -> copyto!(f, v), fields(s), LATER); M.applyBC_ka!(s, Int32(2)); M._newton_sst_bc!(s); s; end
opened(names) = [open(joinpath(OUT, n * ".csv"), "w") for n in names]
A, B, C = opened(("history", "distances", "orders")); println(A, "# lift and drag after the flow was turned by 2 degrees; part 1: from the blow on, part 2: from two chord times later on; dt and t in chord times; inner = iterations inside the time step, drop = what was left of its imbalance\npart,dt,t,cl,cd,inner,drop")
println(B, "# distance between the run with dt and the run with dt/2: lift, drag (root of the mean square over t = 0.1, 0.2, ... 1.0), velocity ux and eddy viscosity (over all cells at t = 1); parts as in history.csv\npart,dt,cl,cd,ux,nut")
println(C, "# order of accuracy in time from two neighbouring lines of distances.csv: log2(distance(2 dt)/distance(dt))\npart,dt,cl,cd,ux,nut")
for (part, begin_with) in ((1, () -> turned(6.0)), (2, later))
    H = []; for dt in DT
        t0 = time(); s = begin_with(); m = start(s); clock = M.newton_time_init(s; dt); r = M.newton_time_march!(s, m, clock; nsteps=round(Int, 1/dt), quiet=true, cfl=1e4, inner_max=40, inner_tol=1e-8, inner_abs=1e-13, KW...)
        all(x -> x.ok, r.records) || error("a time step of dt = $dt did not close"); k = round(Int, 0.1/dt); q = [x for x in r.records if x.step % k == 0]; push!(H, (; cl=[x.cl for x in q], cd=[x.cd for x in q], ux=inner(s, s.ux), nut=inner(s, s.nut)))
        foreach(x -> @printf(A, "%d,%g,%.5f,%.12g,%.12g,%d,%.1e\n", part, dt, x.step*dt, x.cl, x.cd, x.inner, x.drop), r.records); flush(A); @printf("part %d, dt %g: %d steps, %.0f s\n", part, dt, length(r.records), time() - t0); flush(stdout)
    end
    D = [(; cl=rms(H[i].cl, H[i+1].cl), cd=rms(H[i].cd, H[i+1].cd), ux=rms(H[i].ux, H[i+1].ux), nut=rms(H[i].nut, H[i+1].nut)) for i in 1:length(DT)-1]
    foreach((dt, d) -> @printf(B, "%d,%g,%.6e,%.6e,%.6e,%.6e\n", part, dt, d...), DT, D); foreach(i -> @printf(C, "%d,%g,%.4f,%.4f,%.4f,%.4f\n", part, DT[i], (log2(D[i-1][k]/D[i][k]) for k in 1:4)...), 2:length(D))
end
foreach(close, (A, B, C)); foreach(f -> println(read(joinpath(OUT, f), String)), ("checks.csv", "distances.csv", "orders.csv"))
