using Test, LinearAlgebra, Printf
# Flows whose exact answer is known, on coarse meshes: the low-speed solver must come as close as its scheme allows, and closer at the designed rate on finer meshes and with shorter time steps.
# The full checks, on finer meshes, are the cases of Validation/code_verification. CPU, about two minutes with 4 threads.
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_known_solutions.jl
const SOLVER = get(ENV, "SOLVER", normpath(joinpath(@__DIR__, "..", "..", "solvers", "pbcav_s1030")))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); using .PBCav; const P = PBCav
"The solver's default scheme and step, written out: second-order upwind convection, pressure and velocity solved together."
const STEP = (coupling=:coupled, cpl_eta=0.1, cpl_newton=true, cpl_abs=0.1, cpl_restart=30, cpl_maxit=300, cpl_au=0.8, cpl_sweeps=1, cpl_vcycles=1, rc_weight=:linear, rhie_chow=:on,
    predict_reject=true, n_outer_max=60, convection=:linear_upwind_unlimited, conv_gradient=:unit, nonorth=1.0)
now(a) = Array(P.lev(a, 2))      # the field at the newest time level
run!(m, bc, f0; t_end, steady_tol=0.0, on_step=nothing, kw...) = (st = P.allocate_state(m); P.init_state!(st, m, f0); more = on_step === nothing ? (;) : (; on_step);
    r = P.pbcav_run!(st, m, bc, P.PBConfig(; STEP..., kw...); wall_cap=600.0, t_end, steady_tol, more...); (st, r))
"Mean errors (root of the mean square over the area) of u, v and the pressure; the pressure without its mean, which is free."
function errors(m, st, exact)
    V = Array(m.vol); E = exact.(Array(m.xc), Array(m.yc)); e = [now(a) .- getindex.(E, k) for (k, a) in enumerate((st.ux, st.uy, st.p))]; e[3] .-= sum(V.*e[3])/sum(V); [sqrt(sum(V.*q.^2)/sum(V)) for q in e]
end
const START = time(); order(a, b) = log2.(a./b); show_(what, x) = (println(@sprintf("%4.0f s  ", time() - START), rpad(what, 62), join((@sprintf("%.4g", q) for q in x), "  ")); flush(stdout))

@testset "flows with a known answer" begin
    @testset "channel: the parabola, whose error is known exactly" begin
        for n in (8, 16)
            m = P.build_faces(P.box_blocks(n, n; periodic=(true, false))); bc = P.bcset(m; kinds=Dict(P.BT_S => P.BC_NOSLIP, P.BT_N => P.BC_NOSLIP))
            st, r = run!(m, bc, (x, y) -> (0.0, 0.0, 0.0); t_end=5000.0, steady_tol=1e-10, mu=0.01, dt=20.0, mom_tol=1e-12, theta_tol=1e-11, p_maxit=400, mms=P.MMSPoiseuille(; G=0.08, mu=0.01))
            y = Array(m.yc); d = maximum(abs, now(st.ux) .- 4 .* y .* (1 .- y) .- 1/n^2); show_("channel, $n cells: $(r.outcome), $(r.nstep) steps, distance", d); @test r.outcome === :STEADY && d < 1e-8      # three-point differences leave 1/n^2 everywhere
        end
    end
    @testset "moving wall on a distorted mesh: a straight line" begin
        e = map((16, 32)) do n
            m = P.build_faces(P.box_blocks(n, n; periodic=(true, false), distort=0.1)); bc = P.bcset(m; kinds=Dict(P.BT_S => P.BC_NOSLIP, P.BT_N => P.BC_MOVING_WALL), values=Dict(P.BT_N => (1.0, 0.0, 0.0)))
            st, r = run!(m, bc, (x, y) -> (y, 0.0, 0.0); t_end=5000.0, steady_tol=1e-9, theta_drive=:zero_mean, mu=0.01, dt=10.0, mom_tol=1e-11, theta_tol=1e-11, p_maxit=400); @test r.outcome === :STEADY; errors(m, st, (x, y) -> (y, 0.0, 0.0))
        end
        show_("moving wall: orders of u, v, pressure", order(e...)); @test all(>=(1.8), order(e...)[1:2])
    end
    @testset "closed box with a made-up flow: second order" begin
        e = map((16, 32)) do n
            m = P.build_faces(P.box_blocks(n, n; distort=0.1)); f = P.MMSTrig(); exact(x, y) = P.mms_exact(f, x, y, 0.0); bc = P.bcset(m; kinds=Dict(t => P.BC_INLET for t in (P.BT_W, P.BT_E, P.BT_S, P.BT_N))); P.set_bc_from_mms!(bc, m, f, 0.0)
            st, r = run!(m, bc, exact; t_end=200.0, steady_tol=1e-7, theta_drive=:zero_mean, mu=f.mu, dt=0.2, mom_tol=1e-9, theta_tol=1e-9, p_maxit=200, mms=f, p_ref=exact(Array(m.xc)[1], Array(m.yc)[1])[3]); @test r.outcome === :STEADY; errors(m, st, exact)
        end
        show_("closed box: errors on 32 cells", e[2]); show_("closed box: orders of u, v, pressure", order(e...)); @test all(>=(1.8), order(e...))
        @test all(e[2] .<= 1.02 .* (2.89498e-3, 2.08421e-3, 2.06909e-3))      # as on 1 January 2027; a better scheme may be closer
    end
    @testset "decaying vortices: the rate at which they lose energy" begin
        nu = 0.01; exact(x, y) = (-cos(2pi*x)*sin(2pi*y), sin(2pi*x)*cos(2pi*y), -0.25*(cos(4pi*x) + cos(4pi*y)))
        e = map((16, 32)) do n
            m = P.build_faces(P.box_blocks(n, n; periodic=(true, true), distort=0.1)); bc = P.bcset(m; kinds=Dict{UInt8,P.BCKind}()); V = Array(m.vol); E = Tuple{Float64,Float64}[]
            run!(m, bc, exact; t_end=0.5, on_step=(s, a, b) -> push!(E, (s.t, 0.5*sum(V.*(now(s.ux).^2 .+ now(s.uy).^2)))), theta_drive=:zero_mean, mu=nu, dt=2.5e-3*(32/n)^2, mom_tol=1e-8, theta_tol=1e-9, p_maxit=200, p_ref=exact(Array(m.xc)[1], Array(m.yc)[1])[3])
            near(t) = E[argmin(abs.(first.(E) .- t))]; (ta, Ea), (tb, Eb) = near(0.1), near(0.5); log(Ea/Eb)/(tb - ta)/(16pi^2*nu) - 1
        end
        show_("decaying vortices: error of the rate, 16 and 32 cells", e); @test abs(e[2]) < 0.03 && log2(abs(e[1]/e[2])) >= 1.8      # 2.6 % on 1 January 2027, as in October 2026
    end
    @testset "a flow that swings in time: first order in the time step" begin
        m = P.build_faces(P.box_blocks(16, 16; periodic=(true, true), distort=0.1)); bc = P.bcset(m; kinds=Dict{UInt8,P.BCKind}()); V = Array(m.vol); rms(x) = sqrt(sum(V.*x.^2)/sum(V))
        f = P.mms_zero_mean(P.MMSTrig(; kpx=2pi, kpy=2pi, et=0.5, om=2pi, mu=0.01), m; t=0.0)
        S = map((0.02, 0.01, 0.005)) do dt
            st, _ = run!(m, bc, (x, y) -> P.mms_exact(f, x, y, 0.0); t_end=0.5, mu=f.mu, dt, mom_tol=1e-9, theta_tol=1e-10, p_maxit=200, mms=f, p_ref=P.mms_exact(f, Array(m.xc)[1], Array(m.yc)[1], 0.0)[3]); p = now(st.p); (now(st.ux), now(st.uy), p .- sum(V.*p)/sum(V))
        end
        o = [log2(rms(S[1][k] .- S[2][k])/rms(S[2][k] .- S[3][k])) for k in 1:3]; show_("time step: orders of u, v, pressure", o); @test all(x -> 0.9 <= x <= 1.1, o)
    end
end
