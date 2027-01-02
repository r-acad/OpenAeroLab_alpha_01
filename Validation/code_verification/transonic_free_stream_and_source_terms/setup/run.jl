# run.jl <output folder> : four checks of the transonic solver against exact answers, on the processor; two threads, a few minutes
#   julia --startup-file=no --threads=2 --project=src Validation/code_verification/transonic_free_stream_and_source_terms/setup/run.jl my_results        from the repository's folder
# 1 a uniform stream must stay uniform on the curved mesh around a section; 2 a field that varies linearly must be carried to the cell faces without error on a distorted mesh;
# 3 a smooth field must be carried there with an error that falls with the square of the cell size; 4 the source terms of the Spalart-Allmaras model must be those of NASA's published formulas.
foreach(k -> delete!(ENV, k), ("LUDWIG_SST_VARIANT", "LUDWIG_SST_A1", "LUDWIG_SA_COMP")); ENV["LUDWIG_KINETIC_FLUX"] = "lowmach_shear"; ENV["LUDWIG_KINETIC_SHEAR_FLOOR"] = "0.15"; ENV["LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS"] = ""        # the face flux of Airfoil Lab
using KernelAbstractions, StaticArrays, LinearAlgebra, TOML, SHA, Dates, Serialization, Printf
const LBM_F = Float32; const ROOT = normpath(joinpath(@__DIR__, "..", "..", "..", "..")); const OUT = mkpath(abspath(ARGS[1]))
foreach(f -> include(joinpath(ROOT, "src", f)), (joinpath("collision", "lattice.jl"), joinpath("cmesh", "cmesh_gen.jl"), joinpath("cmesh", "cmesh_metrics.jl"), joinpath("compressible", "cmesh_solver_ka.jl"))); const M = CMeshSolverKA
solver(X, Y, niw, nif, T) = (met = CMeshMetrics.build_metrics(X, Y, niw, nif; trip_upper=0.0, trip_lower=0.0, scalar_type=T); q = build_d3q39_static(T); (M.build_sol_ka(KernelAbstractions.CPU(), met; drot=T(2), cxv=q[1], cyv=q[2], czv=q[3], wv=q[4], scalar_type=T), met))
# 1: uniform stream on the mesh of the implicit solver around the RAE 2822, all boundaries open: what is left of the flow equations in each cell, over what flows through its faces
foil = CMeshGen.read_airfoil_dat(joinpath(@__DIR__, "rae2822.dat")); msh = CMeshGen.marched_airfoil_mesh(foil; n_foil=384, n_wake=64, n_normal=64, dn1=1.2e-5, alpha_deg=2.0, far=30.0, wake_aspect=200.0).mesh
open(joinpath(OUT, "uniform_stream.csv"), "w") do o
    println(o, "# uniform stream on a mesh of $(msh.NI) x $(msh.NJ) cells around the RAE 2822: largest imbalance of a cell over what flows through its faces\nbits,mach,alpha,mass,momentum_x,momentum_y,energy")
    for T in (Float32, Float64), mach in (0.15, 0.73), a in (0.0, 4.0, 12.0)
        s, met = solver(msh.X, msh.Y, msh.NIW, msh.NIF, T); s.nu_lam = T(0); s.gam = T(0); s.fullvisc = Int32(1); s.wall_flux = false; M.set_airfoil_muscl_ka!(s, msh.X, msh.Y; limiter=:venkat); M.newton_unlimited_reconstruction!(s); M.set_freestream_ka!(s, mach, a)
        M.refresh_raw_residual_ka!(s; wallmode=Int32(0)); U = hypot(Float64(s.uxi), Float64(s.uyi)); r0 = Float64(s.rho_inf); p = r0*M.CS2*s.T_inf; ref = (r0*U, r0*U^2 + p, r0*U^2 + p, U*(r0*(s.eint*s.T_inf + U^2/2) + p)); e = zeros(4)
        for j in 1:s.NJ, i in 1:s.NI
            L = hypot(met.Six[i, j], met.Siy[i, j]) + hypot(met.Six[i+1, j], met.Siy[i+1, j]) + hypot(met.Sjx[i, j], met.Sjy[i, j]) + hypot(met.Sjx[i, j+1], met.Sjy[i, j+1]); foreach((k, d) -> e[k] = max(e[k], abs(Float64(d[i, j]))/(L*ref[k])), 1:4, (s.dc_r, s.dc_mx, s.dc_my, s.dc_e))
        end
        @printf(o, "%d,%g,%g,%.3e,%.3e,%.3e,%.3e\n", 8sizeof(T), mach, a, e...)
    end
end
# 2 and 3: a known field at the cell centres of a stretched and sheared rectangle; what the solver carries to the faces against the field there
function rectangle(k)
    ni, nj = 20k, 16k; X = [i/ni + 0.2*(j/nj)^2 + 0.08*(i/ni)*(j/nj)^2 for i in 0:ni, j in 0:nj]; Y = [(j/nj)^2 + 0.1*(i/ni) + 0.1*(i/ni)^2*(j/nj)^2 for i in 0:ni, j in 0:nj]; X, Y, ni, nj
end
function carried(k, field, limited)        # largest and mean error of the face values inside the mesh, for density, two velocities, temperature; without limiter or with the limiter for transonic flow
    X, Y, ni, nj = rectangle(k); s, _ = solver(X, Y, 0, ni, Float64); M.set_freestream_ka!(s, 0.3, 4.0); s.nu_lam = 0.0; s.gam = 0.0; s.fullvisc = Int32(1); g = s.g; x = zeros(size(s.rho)); y = zeros(size(s.rho)); mid(A, i, j) = (A[i, j] + A[i+1, j] + A[i, j+1] + A[i+1, j+1])/4
    for j in 1:nj, i in 1:ni; x[i+g, j+g] = mid(X, i, j); y[i+g, j+g] = mid(Y, i, j); end
    for (A, B) in ((X, x), (Y, y))        # the row of cells outside mirrors the one inside at the boundary face
        for j in 1:nj; B[g, j+g] = A[1, j] + A[1, j+1] - B[g+1, j+g]; B[g+ni+1, j+g] = A[end, j] + A[end, j+1] - B[g+ni, j+g]; end
        for i in 1:ni; B[i+g, g] = A[i, 1] + A[i+1, 1] - B[i+g, g+1]; B[i+g, g+nj+1] = A[i, end] + A[i+1, end] - B[i+g, g+nj]; end
    end
    foreach((n, f) -> copyto!(getproperty(s, n), f.(x, y)), (:rho, :ux, :uy, :T), field); limited ? M.set_airfoil_muscl_ka!(s, X, Y; limiter=:venkat_chord, smooth_coefficient=0.2f0) : (M.set_airfoil_muscl_ka!(s, X, Y; limiter=:venkat); M.newton_unlimited_reconstruction!(s)); w = M._AIRFOIL_MUSCL[s]; M._airfoil_muscl_prepare!(s, w); q = Array(w.states); worst = zeros(4); sum2 = zeros(4); n = 0
    for j in 3:nj-2, i in 3:ni-2, f in 1:4        # two rows from the boundary on
        a, b = f == 1 ? ((i, j), (i, j+1)) : f == 2 ? ((i+1, j), (i+1, j+1)) : f == 3 ? ((i, j), (i+1, j)) : ((i, j+1), (i+1, j+1)); fx = (X[a...] + X[b...])/2; fy = (Y[a...] + Y[b...])/2; n += 1
        for m in 1:4; d = abs(q[i, j, m, f] - field[m](fx, fy)); worst[m] = max(worst[m], d); sum2[m] += d^2; end
    end; (worst, sqrt.(sum2 ./ n), ni, nj)
end
linear = ((x, y) -> 1 + 0.01x + 0.02y, (x, y) -> 0.2 + 0.03x - 0.01y, (x, y) -> 0.03 - 0.02x + 0.04y, (x, y) -> 1 + 0.02x - 0.01y)
smooth = ((x, y) -> 1 + 0.1sin(2x + y), (x, y) -> 0.2 + 0.1cos(3x - 2y), (x, y) -> 0.1sin(2x)*cos(2y), (x, y) -> 1 + 0.1cos(x + 2y))
l = [carried(1, linear, b) for b in (false, true)]; E = [carried(k, smooth, b) for k in (1, 2, 4, 8, 16), b in (false, true)]
open(joinpath(OUT, "linear_field.csv"), "w") do o; @printf(o, "# linear field on a distorted mesh of %d x %d cells: largest error at a cell face; setting 1 = without limiter, 2 = with the limiter for transonic flow\nsetting,rho,ux,uy,temperature\n", l[1][3], l[1][4]); foreach(b -> @printf(o, "%d,%.3e,%.3e,%.3e,%.3e\n", b, l[b][1]...), 1:2); end
open(joinpath(OUT, "smooth_field.csv"), "w") do o
    println(o, "# smooth field on distorted meshes: root of the mean square error at the cell faces; cells = along the longer side; settings as in linear_field.csv\nsetting,cells,rho,ux,uy,temperature"); foreach(b -> foreach(e -> @printf(o, "%d,%d,%.6e,%.6e,%.6e,%.6e\n", b, e[3], e[2]...), E[:, b]), 1:2)
end
open(joinpath(OUT, "orders.csv"), "w") do o; println(o, "# order of accuracy from two neighbouring meshes of smooth_field.csv\nsetting,cells,rho,ux,uy,temperature"); foreach(b -> foreach(i -> @printf(o, "%d,%d,%.4f,%.4f,%.4f,%.4f\n", b, E[i, b][3], log2.(E[i-1, b][2] ./ E[i, b][2])...), 2:size(E, 1)), 1:2); end
# 4: the source terms of the Spalart-Allmaras model in the settled flow about a small section, cell by cell, against the formulas written out again
const ND = let xs = [0.5*(1 - cospi(k/24)) for k in 0:24]
    yt(x) = x == 1.0 ? 0.0 : 5*0.12*(0.2969*sqrt(x) - 0.126x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4); af = CMeshGen.AirfoilPts(vcat(reverse(xs), xs[2:end]), vcat(-reverse(yt.(xs)), yt.(xs[2:end])))
    CMeshGen.generate_cmesh(af; n_foil=48, n_wake=12, n_normal=20, dn1=0.003, growth_max=1.8, R_ff=20.0, L_wake=20.0, smooth_iters=60, bl_freeze=5)
end
function section(mach, alpha; comp=0.0)
    s, _ = solver(ND.X, ND.Y, ND.NIW, ND.NIF, Float64); s.wall_flux = true; s.fullvisc = Int32(1); M.set_airfoil_muscl_ka!(s, ND.X, ND.Y; limiter=:venkat_chord, smooth_coefficient=0.2f0); M.set_freestream_ka!(s, mach, alpha); s.nu_lam = hypot(s.uxi, s.uyi)/1e5
    M.set_sst_ka!(s); M.applyBC_ka!(s, Int32(2)); M.prepare_dt_ka!(s, 0.45f0); M.set_newton_sa!(s; comp)
end
function settled(s); m = M.newton_rans_init(s; cfl=5.0, agg=(4, 4)); M.newton_rans_march!(s, m; nsteps=120, cflmax=1e3, growth=1.5, every=10, quiet=true, rre=(3, 8), load_tol=1e-9, window=10, blocks=:roe, delta=0.3, lintol=0.05, maxit=60); s; end
function formulas(nt, nu, d, Om)        # production and destruction as on the page of NASA's turbulence site, standard model with ft2 and the limit of note 1(c)
    cb1 = 0.1355; cb2 = 0.622; sigma = 2/3; kappa = 0.41; cw1 = cb1/kappa^2 + (1 + cb2)/sigma; cw2 = 0.3; cw3 = 2.0; chi = nt/nu; fv1 = chi^3/(chi^3 + 7.1^3); fv2 = 1 - chi/(1 + chi*fv1); ft2 = 1.2*exp(-0.5chi^2); Sb = nt/(kappa^2*d^2)*fv2
    St = Sb >= -0.7Om ? Om + Sb : Om + Om*(0.7^2*Om + 0.9Sb)/((0.9 - 2*0.7)*Om - Sb); r = min(nt/(St*kappa^2*d^2), 10.0); g = r + cw2*(r^6 - r); fw = g*((1 + cw3^6)/(g^6 + cw3^6))^(1/6); cb1*(1 - ft2)*St*nt, (cw1*fw - cb1/kappa^2*ft2)*(nt/d)^2
end
function sources(s, comp)        # largest difference over the cells, relative to the terms; and the largest share of the compressibility term
    st = M._NEWTON_SA[s]; c = st.coef; q = st.geo; g = s.g; M._newton_sst_bc!(s); M._newton_sa_coeffs!(s, c, q); worst = 0.0; share = 0.0
    for j in 1:s.NJ, i in 1:s.NI
        a, b = i + g, j + g; J = q.xxi[i, j]*q.yet[i, j] - q.xet[i, j]*q.yxi[i, j]; grad(f) = (u = (f[a+1, b] - f[a-1, b])/2; v = (f[a, b+1] - f[a, b-1])/2; ((u*q.yet[i, j] - v*q.yxi[i, j])/J, (-u*q.xet[i, j] + v*q.xxi[i, j])/J))
        (ux, uy), (vx, vy) = grad(s.ux), grad(s.uy); nx, ny = grad(s.tk); n0 = s.tk[a, b]; P, D = formulas(n0, c.sf2[i, j], s.wdist[i, j], abs(uy - vx)); C = 0.622/(2/3)*(nx^2 + ny^2); K = comp*n0^2/(1.4*(2/3)*s.T[a, b])*(ux^2 + uy^2 + vx^2 + vy^2)
        ours = c.sk[i, j] - c.dk[i, j]*n0; worst = max(worst, abs(ours - (P*s.gammat[i, j] - D + C - K))/(abs(P) + abs(D) + C + K + 1e-300)); share = max(share, K/(abs(P) + abs(D) + C + 1e-300))
    end; worst, share
end
open(joinpath(OUT, "source_terms.csv"), "w") do o
    println(o, "# source terms of the Spalart-Allmaras model in $(ND.NI*ND.NJ) cells: largest difference from the formulas over the size of the terms; correction = constant of the compressibility term, share = its largest part of the terms\ncase,mach,alpha,correction,difference,share")
    for (n, mach, alpha, comp) in ((1, 0.3, 4.0, 0.0), (2, 0.75, 3.0, 3.5)); s = settled(section(mach, alpha; comp)); w, h = sources(s, comp); @printf(o, "%d,%g,%g,%g,%.3e,%.3e\n", n, mach, alpha, comp, w, h); end
end
foreach(f -> println(f, "\n", read(joinpath(OUT, f), String)), ("uniform_stream.csv", "linear_field.csv", "smooth_field.csv", "orders.csv", "source_terms.csv"))
