# Stage 21: method=sqp of optimize_airfoil.jl (user instruction of 23 Nov 2026: "When you can, implement SQP"). Included after
# opt_constraints.jl; uses its globals (smooth, say, num).
#
# The step of each iteration is the solution of the quadratic programme
#     minimise  g.d + 1/2 d.B d    subject to   a_i.d = 0 for every held bound (the active set),   largest |d| <= the trust radius,
# with B a quasi-Newton approximation of the Hessian of the Lagrangian (drag at fixed lift; the bounds are linear in the
# displacement to first order, so the Lagrangian's curvature is the drag's):
#   - B^-1 = H is the limited-memory BFGS operator built from the last `sqp_memory` (8) pairs (s, y), s the displacement of
#     the surface nodes along their normals between two accepted designs, y the change of the reduced gradient (dC_D per
#     node, at fixed lift), with the first approximation H0 = gamma S: S the low-pass smoothing the other methods step
#     with (so without pairs the step is theirs), gamma = s.y / y.S y of the newest pair. A pair with s.y <= 0 is skipped;
#   - the programme with the held bounds as equalities has the closed form the other methods already use
#     (constrained_direction_multi) with H in place of S: d = -H (g - sum beta_i a_i), (a_i.H a_j) beta = a_i.H g; a bound whose
#     multiplier is negative is released and the programme solved again (free_direction);
#   - the solution has a natural length (the Newton step). The trial is the solution itself when its largest displacement is
#     inside the trust radius, otherwise the solution shortened to the radius; a trial that fails (the flow does not
#     converge, or the drag does not fall) is shortened as with the other methods. The radius doubles after a step that hit
#     it and delivered more than 0.75 of the quadratic model's drag change, halves below 0.25, and otherwise stays;
#   - the geometric bounds are restored exactly after every trial (retract_bounds), so the merit function is the drag itself;
#     bounds on flow quantities (pitching moment, low-speed maximum lift, buffet) are tested on the trial as before.
#   keys: method=sqp, sqp_memory (8)
using LinearAlgebra
SQP_M = Int(num("sqp_memory", 8))
"The pairs (s, y), the scale gamma of H0, the record of the last gradient (outline, normals, gradient per node), the natural length of the current step."
const SQP = (S=Vector{Float64}[], Y=Vector{Float64}[], gamma=Ref(1.0), last=Ref{Any}(nothing), nat=Ref(Inf))
sqp_ready() = !isempty(SQP.S)
sqp_reset!() = (empty!(SQP.S); empty!(SQP.Y); SQP.gamma[] = 1.0; nothing)
"H applied to a gradient given per unit surface length on the interior nodes: a normal displacement field (two-loop recursion)."
function sqp_apply(v, gr)
    q = gr.ds .* v; K = length(SQP.S); al = zeros(K)
    for i in K:-1:1; al[i] = dot(SQP.S[i], q) / dot(SQP.S[i], SQP.Y[i]); q .-= al[i] .* SQP.Y[i]; end
    r = SQP.gamma[] .* smooth(q ./ gr.ds, gr)
    for i in 1:K; be = dot(SQP.Y[i], r) / dot(SQP.S[i], SQP.Y[i]); r .+= SQP.S[i] .* (al[i] - be); end
    r
end
"""At the gradient of a new iteration: the pair of the step just made (the outline's displacement along the old normals, the
change of the reduced gradient per node) joins the memory, and this iteration's outline and gradient are recorded."""
function sqp_record!(px, py, gr, g)
    gh = gr.ds .* g; old = SQP.last[]
    if old !== nothing
        s = (px[2:end-1] .- old.px[2:end-1]) .* old.nx .+ (py[2:end-1] .- old.py[2:end-1]) .* old.ny
        if maximum(abs, s) > 0
            y = gh .- old.gh; sy = dot(s, y)
            if sy > 1e-8 * norm(s) * norm(y)
                push!(SQP.S, s); push!(SQP.Y, y); length(SQP.S) > SQP_M && (popfirst!(SQP.S); popfirst!(SQP.Y))
                SQP.gamma[] = sy / dot(y, smooth(y ./ gr.ds, gr))
                say(@sprintf("   quasi-Newton: pair %d of %d in memory (s.y %.3e, scale of the first approximation %.3e)", length(SQP.S), SQP_M, sy, SQP.gamma[]))
            else
                say(@sprintf("   quasi-Newton: the pair of the last step is skipped (s.y %.3e: no positive curvature along it)", sy))
            end
        end
    end
    SQP.last[] = (px=copy(px), py=copy(py), nx=copy(gr.nx), ny=copy(gr.ny), gh=gh); nothing
end
"The drag change the quadratic model predicts for a step of largest displacement a along the programme's solution (natural length nat, first-order slope per unit displacement)."
sqp_model(a, slope, nat) = a * slope * (isfinite(nat) ? 1 - a / (2 * nat) : 1.0)
"The next trust radius after an accepted step of size a (radius before the trials acap, natural length nat, ratio of the actual drag change to the model's)."
function sqp_radius(a, acap, nat, rq, amin, amax)
    r = a < 0.99 * min(acap, nat) ? a : acap                 # a step the trials had to shorten sets the radius
    rq > 0.75 && a >= 0.99 * acap && (r = min(2a, amax))     # the radius was the limit and the model held: larger
    rq < 0.25 && (r = max(0.5a, 2 * amin))                   # the model failed: smaller
    r
end
