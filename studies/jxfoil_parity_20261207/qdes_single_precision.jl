# Stage 7: does XFOIL's single precision explain the differences to it where they are largest (end constraints; a segment beside a
# sharp trailing edge)? XFOIL's solution leaves, in the Float64 stream-function equations, residuals of rms 4.0e-7 (NACA 4412 file)
# and 1.5e-6 (the sharp-edged section): qdes_roundoff.txt. Here the same size of error is put into the session's own equations: a
# fixed random vector of that rms is added to the stream-function residuals of every Newton iteration (20 vectors a case), and the
# designs that result are compared with the unperturbed Float64 design. Beside them: XFOIL's own differences (qdes/x_<tag>.dum).
# (First try, kept as a note: solving the Newton systems in Float32 with Float64 residuals changes nothing, 1e-7; the error that
#  matters is the one of the residuals.)
#   julia --startup-file=no --project=<worktree JXfoil> qdes_single_precision.jl
using JXfoil, Printf, LinearAlgebra, Random, Statistics
const J = JXfoil
here = @__DIR__
for l in eachline(joinpath(here, "cases_qdes.txt"))
    (isempty(strip(l)) || startswith(l, "#")) && continue
    tag, sec, alpha, mach, s1, s2, rl, ops = split(l, '|'); i1 = parse(Int, s1); i2 = parse(Int, s2)
    tag in ("bump_4412_up", "bump_4412_lo", "cpxx_4412", "te_4412", "bump_n66_up", "bump_n66_lo", "cpxx_n66", "te2_n66") || continue
    rms = occursin("n66", sec) ? 1.5e-6 : 4.0e-7
    af = load_airfoil(joinpath(here, sec)); qn = parse.(Float64, readlines(joinpath(here, "qdes", "q_$tag.txt"))); n = length(qn)
    function run(; kw...)
        m = J.mixed_inverse(af; alpha = parse(Float64, alpha), mach = parse(Float64, mach), cpxx = occursin("CPXX", ops))
        J.set_mixed_segment!(m, i1, i2); J.set_mixed_speed!(m, qn); J.mixed_airfoil!(m; iterations = 12, kw...); m
    end
    m0 = run()
    dd = Float64[]; dx = Float64[]; dq = Float64[]
    for seed in 1:20
        e = rms .* randn(MersenneTwister(seed), n)
        m = run(; tolerance = false, linsolve = (A, b) -> (b2 = copy(b); b2[1:n] .+= e; A \ b2))
        push!(dd, maximum(abs.(m.qdof .- m0.qdof))); push!(dx, maximum(hypot.(m.x .- m0.x, m.y .- m0.y))); push!(dq, maximum(abs.(m.gam .- m0.gam)))
    end
    L = readlines(joinpath(here, "qdes", "x_$tag.dum")); h = parse.(Float64, split(L[1])); v = [parse.(Float64, split(r)) for r in L[2:end]]
    xd = maximum(abs.(h[3:6] .- m0.qdof)); xx = maximum(hypot.([r[2] for r in v] .- m0.x, [r[3] for r in v] .- m0.y)); xq = maximum(abs.([r[4] for r in v] .- m0.gam))
    @printf("%-13s residual error of rms %.1e, 20 samples: free parameters move by %.1e (median) to %.1e (largest), nodes by %.1e to %.1e, speeds by %.1e to %.1e;  XFOIL differs by %.1e, %.1e, %.1e\n",
            tag, rms, median(dd), maximum(dd), median(dx), maximum(dx), median(dq), maximum(dq), xd, xx, xq)
end
