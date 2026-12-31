# Stage 21 with the buffet bound (development notes section 70): one evaluation of the buffet point of a design, for the
# optimiser (opt_buffet.jl) and for its worker processes. The base flow on a given mesh at a given incidence is converged by
# the direct Newton iteration from a nearby state; the buffet mode is then either searched (shift-invert Arnoldi, the least
# damped converged mode of a Strouhal band) or followed from a known pair by inverse iteration (two stages, the second with
# the left vector): the tools of ../unsteady (global_modes.jl, mode_sens.jl), as shape_scan.jl uses them.
isdefined(Main, :refine) || include(joinpath(@__DIR__, "..", "unsteady", "mode_sens.jl"))
using LinearAlgebra, Printf

"The prototype workspace (the job, the vortex an unknown) and the cold residuals of this process."
const BUF_PROTO = Ref{Any}(nothing)
"Load the job in this process (a worker); `blas` threads for the direct solver."
function buf_init(jobdir, level, blas)
    L = load_job(jobdir; level, vortex=true); x = getq(L); ref = cold_reference(L); setq!(L, x)
    BLAS.set_num_threads(blas); BUF_PROTO[] = (L, ref); true
end
buf_worst(L, x, ref) = maximum(collect(residual_norms(L, residual(L, x))) ./ ref)

"""The buffet point on the mesh `nd`: the flow at Mach `mach` and incidence `alb` (degrees), by the direct Newton iteration
from `x0` (a converged state at incidence `al0` on this or a nearby mesh; the incidence moves in steps of at most `da`), and
the mode: followed from the pair (`lam`, `v`), or searched round the Strouhal numbers `shifts` when `lam` is nothing (the
least damped converged mode with a Strouhal number inside `band`). Returns a record: ok, why, sigma (growth rate, U/c), st,
lam, cl, cd, steps (Newton), rr and rl (residuals of the pair), secs; with `keep` also the state x and the vector v."""
function buf_eval(nd, x0, mach, al0, alb, da, lam, v; shifts=(0.07,), band=(0.04, 0.10), m=80, keep=false)
    t0 = time(); fail(why) = (ok=false, why=why, sigma=NaN, st=NaN, lam=complex(NaN), cl=NaN, cd=NaN, steps=0, rr=NaN, rl=NaN, secs=time() - t0, x=nothing, v=nothing)
    try
        L0, ref = BUF_PROTO[]; L = lin_on_nodes(L0, nd); x = copy(x0); steps = 0
        n = max(1, ceil(Int, abs(alb - al0) / da - 1e-9))
        for k in 1:n
            set_param!(L, x, mach, al0 + (alb - al0) * k / n)
            x, hist, _ = direct_newton!(L, x; steps=14, tol=1e-11, ref=ref, r=2, tol6=1e-9, verbose=false); steps += length(hist) - 1
            w = buf_worst(L, x, ref)
            w < 1e-8 || return fail(@sprintf("the flow ended at %.1e of cold at %.4f deg after %d Newton steps", w, L.alpha, length(hist) - 1))
        end
        cl, cd = loads(L, x); N = length(x) - 1; U = hypot(Float64(L.s.uxi), Float64(L.s.uyi))
        Lf = frozen(L, x); J, _ = jacobian(Lf, x[1:N]; verbose=false); Mm = time_mass_matrix(Lf, x[1:N]); sc = unknown_scales(Lf, x[1:N])
        if lam === nothing
            best = nothing
            for st in shifts
                ls, rs, vs, _ = modes_near(J, Mm, complex(0.0, 2pi * st * U); m=m, nev=8, scale=sc)
                for (l, r, q) in zip(ls, rs, vs)
                    s = imag(l) / (2pi * U); (r < 1e-6 && band[1] <= s <= band[2]) || continue
                    (best === nothing || real(l) > real(best[1])) && (best = (l, q))
                end
            end
            best === nothing && return fail(@sprintf("no converged mode with a Strouhal number between %.3f and %.3f", band[1], band[2]))
            lam, v = best
        end
        l1, v1, _, _, _ = refine(J, Mm, lam, v; scale=sc, left=false, its=5)
        l2, v2, _, rr, rl = refine(J, Mm, l1, v1; scale=sc, left=true, its=5)
        rr < 1e-6 || return fail(@sprintf("the pair did not converge (residual %.1e)", rr))
        (ok=true, why="", sigma=real(l2) / U, st=imag(l2) / (2pi * U), lam=l2, cl=cl, cd=cd, steps=steps, rr=rr, rl=rl, secs=time() - t0, x=keep ? x : nothing, v=keep ? v2 : nothing)
    catch err
        fail(first(sprint(showerror, err), 160))
    end
end
