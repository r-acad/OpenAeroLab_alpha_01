# Stage 20, checks J-1 and J-2 (development notes section 58): the system's residual at a saved state, and the assembled Jacobian
# against finite-difference directional derivatives of the residual, with stencil radius 2 and 3.
#   LUDWIG_KINETIC_FLUX=... julia --startup-file=no --threads=8 --project=src check_jacobian.jl results/<tag> <level>
include(joinpath(@__DIR__, "exact_lin.jl"))
using Random
dir = ARGS[1]; level = parse(Int, ARGS[2])
L = load_job(joinpath(CAMPAIGN, dir); level)
s = L.s; x = getq(L); N = nunk(L)
@printf("%s, level 1/%d: %d x %d cells, %d unknowns; flux %s, SST %s, floor %s\n", dir, level, s.NI, s.NJ, N,
    get(ENV, "LUDWIG_KINETIC_FLUX", "default"), get(ENV, "LUDWIG_SST_VARIANT", "default"), get(ENV, "LUDWIG_KINETIC_SHEAR_FLOOR", "-"))
t = time(); R = residual(L, x); t1 = time() - t; t = time(); R = residual(L, x); t2 = time() - t
six = collect(residual_norms(L, R))
d = M.steady_airfoil_diagnostics_ka(s; corrected_wall_metric=true)
@printf("residual evaluation %.3f s (first %.2f s)\n", t2, t1)
@printf("J-2 system residual   : flow %s | k %.3e | omega %.3e | vortex %.3e\n", string(round.(six[1:4]; sigdigits=3)), six[5], six[6], L.vortex ? R[end] : 0.0)
@printf("    public diagnostics: flow %s | k %.3e | omega %.3e\n", string(round.(collect(d.flow_l2); sigdigits=3)), d.turb_k_equation_l2, d.turb_omega_equation_l2)
setq!(L, x)
cl, cd = loads(L, x); @printf("loads CL %.8f CD %.9f\n", cl, cd)
Random.seed!(20261120)
sc = scale_vector(L, x)
vs = [sc .* randn(N) for _ in 1:3]
Js = Dict{Int,Any}()
for r in (2, 3)   # r = 3 as the check of r = 2
    J, info = jacobian(L, x; r)
    Js[r] = J
    for (k, v) in enumerate(vs)
        ref = fd_directional(L, x, v); jv = J * v
        # relative error per equation block, in the scaled norm
        Rc = reshape(view(ref, 1:NV*ncell(L)), NV, :); Jc = reshape(view(jv, 1:NV*ncell(L)), NV, :)
        errs = [norm(Jc[e, :] .- Rc[e, :]) / max(norm(Rc[e, :]), 1e-300) for e in 1:NV]
        @printf("J-1 radius %d, vector %d: relative error per equation %s | all %.2e\n", r, k, string(round.(errs; sigdigits=2)),
            norm(jv .- ref) / norm(ref))
    end
end
D = Js[3] - Js[2]
@printf("radius 3 against 2: |J3 - J2|_F / |J3|_F = %.2e; nonzeros %d and %d\n", norm(D.nzval) / norm(Js[3].nzval), nnz(Js[3]), nnz(Js[2]))
serialize(joinpath(@__DIR__, "work", replace(dir, "/" => "_") * "_L$(level)_jac.jls"), (; x, J=Js[3]))
