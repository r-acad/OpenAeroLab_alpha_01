# run.jl <output folder> : the exact matrix of the transonic solver against differences of its flow equations; two threads, minutes, no graphics card
#   julia --startup-file=no --threads=2 --project=src Validation/code_verification/transonic_exact_matrix/setup/run.jl my_results sst venkat_chord        from the repository's folder; the last word is the limiter, venkat_chord or unlimited (none)
# A small flow is computed first (NACA 0012, Mach 0.7, 2 degrees). At that flow the matrix of all derivatives of the flow equations is multiplied with random vectors; the same products are formed
# by moving the flow a little along each vector, forwards and backwards, and differencing the equations, with eight lengths of the move.
ENV["LUDWIG_KINETIC_FLUX"] = "lowmach_shear"; ENV["LUDWIG_KINETIC_SHEAR_FLOOR"] = "0.15"; delete!(ENV, "LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS"); ENV["CUDA_VISIBLE_DEVICES"] = "-1"; foreach(k -> delete!(ENV, k), ("STAGE20_JAC", "STAGE20_REPO", "LUDWIG_SST_VARIANT"))
const ROOT0 = normpath(joinpath(@__DIR__, "..", "..", "..", "..")); const OUT0 = mkpath(abspath(ARGS[1])); const JOB0 = joinpath(OUT0, "flow"); const TURB0 = length(ARGS) > 1 ? ARGS[2] : "sst"; const LIMITER0 = length(ARGS) > 2 ? ARGS[3] : "venkat_chord"
if !isfile(joinpath(JOB0, "summary.toml"))
    keys0 = ("JOB_TAG" => "flow", "JOB_CASE" => "naca0012", "JOB_TURB" => TURB0, "JOB_LIMITER" => LIMITER0, "JOB_MACH" => "0.7", "JOB_ALPHA" => "2", "JOB_NFOIL" => "192", "JOB_NWAKE" => "32", "JOB_NNORMAL" => "48", "JOB_LEVELS" => "2,1", "JOB_LOAD_TOLS" => "1e-5,1e-5", "JOB_NSTEPS" => "200,200", "TRANSONIC_RESULTS" => OUT0)
    run(pipeline(addenv(`$(Base.julia_cmd()[1]) --startup-file=no --threads=$(Threads.nthreads()) --project=$(joinpath(ROOT0, "src")) $(joinpath(ROOT0, "solvers", "transonic", "drive_case.jl"))`, keys0...); stdout=joinpath(OUT0, "flow.log"), stderr=joinpath(OUT0, "flow_errors.log")))
end
include(joinpath(ROOT0, "solvers", "transonic", "exact", "exact_lin.jl")); using Random
L = load_job(JOB0; level=1); x = getq(L); n = NV*ncell(L); N = nunk(L); t = time(); J, info = jacobian(L, x); seconds = time() - t; R = residual(L, x); setq!(L, x); cl, cd = loads(L, x)
@printf("%d x %d cells, %d unknowns, %d entries, %.0f s; lift %.6f drag %.6f\n", L.s.NI, L.s.NJ, N, nnz(J), seconds, cl, cd)
Random.seed!(20270101); sc = scale_vector(L, x); V = [sc .* randn(N) for _ in 1:3]; part(v, e) = view(reshape(view(v, 1:n), NV, :), e, :); STEPS = 10.0 .^ (-3:-1:-10)
open(joinpath(OUT0, "products.csv"), "w") do o
    println(o, "# matrix times random vector against the central difference of the equations along it: size of the difference over the size of the product; step = largest relative move of any flow quantity\n# exponent = log10 of step; all = the whole system, then its six equations, then the equation of the outer boundary's vortex\nvector,step,exponent,all,mass,momentum_x,momentum_y,energy,turbulence_1,turbulence_2,vortex")
    for (k, v) in enumerate(V); p = J*v; for h in STEPS; d = fd_directional(L, x, v; rel=h); @printf(o, "%d,%.0e,%g,%.3e,%s,%.3e\n", k, h, log10(h), norm(p .- d)/norm(d), join((@sprintf("%.3e", norm(part(p, e) .- part(d, e))/max(norm(part(d, e)), 1e-300)) for e in 1:NV), ","), abs(p[N] - d[N])/max(abs(d[N]), 1e-300)); end; end
end
T = [split(l, ',') for l in readlines(joinpath(OUT0, "products.csv"))[4:end]]; best = [minimum(parse(Float64, r[4]) for r in T if r[1] == string(k)) for k in 1:3]
Js = first(jacobian(L, x; r=3)); wider = norm((Js - J).nzval)/norm(J.nzval)
open(joinpath(OUT0, "checks.csv"), "w") do o
    println(o, "# 1 to 3: smallest difference of each random vector in products.csv; 4: largest entry found outside the pattern in which the matrix is stored; 5: change of the matrix when a wider pattern is used, relative\ncheck,value"); foreach((k, b) -> @printf(o, "%d,%.3e\n", k, b), 1:3, best); @printf(o, "4,%.3e\n5,%.3e\n", info.leak, wider)
end
open(joinpath(OUT0, "flow.csv"), "w") do o; @printf(o, "# the flow at which the matrix is taken\ncells,unknowns,entries,seconds,cl,cd\n%d,%d,%d,%.1f,%.6f,%.6f\n", ncell(L), N, nnz(J), seconds, cl, cd); end
foreach(f -> println(f, "\n", read(joinpath(OUT0, f), String)), ("flow.csv", "products.csv", "checks.csv"))
