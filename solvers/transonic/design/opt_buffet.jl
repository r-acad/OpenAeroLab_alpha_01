# Stage 21 (development notes section 70): the buffet bound of optimize_airfoil.jl. Included by it after opt_constraints.jl
# when the key `buffet` is present; uses its globals (L0, REF, kv, num, say, smooth, deform, OUT, jobdir, level).
#
# THE BOUND: no buffet at the design point, with a margin in incidence. The BUFFET POINT of a design is the same Mach number
# at the trimmed design incidence plus `buffet_margin` degrees; the growth rate of the buffet mode there (the least damped
# global mode of the Strouhal band, validation/../transonic/unsteady/global_modes.jl) is not above `buffet_max`:
#     sigma(outline, alpha_design + margin) <= buffet_max        (U/c; default 0: neutrally stable at the margin).
# Sections 66 and 68 of the development notes: the eigenvalue is a rough function of the parameters (the shock limiter), so
# its derivative at a point is not usable; the slopes here are FINITE differences over steps of `buffet_h` chord, each from
# a re-converged base flow and a recomputed eigenvalue (buffet_eval.jl), along the same smooth displacement fields the
# step is made of. The flow of the buffet point is carried from one design to the next (direct Newton from the previous
# one) and the mode is followed by inverse iteration; far from the bound it is searched afresh every few iterations.
#   buffet=on                  the bound is in the problem
#   buffet_margin (0.5 deg)    the buffet point's incidence above the trimmed design incidence
#   buffet_max (0)             the largest growth rate allowed at the buffet point (U/c)
#   buffet_st (0.07), buffet_stmin (0.04), buffet_stmax (0.10)   shifts of the search and the band of the mode (Strouhal numbers)
#   buffet_near (0.03)         within this of the bound the value is followed in every iteration and every accepted trial
#   buffet_act (0.01)          within this of the bound the gradient is taken and the bound is held to first order
#   buffet_every (5)           far from the bound: iterations between two searches
#   buffet_gevery (3)          iterations between two gradients while the bound is held
#   buffet_h (1e-3 chord), buffet_diff (central | forward), buffet_upper (0.1,0.25,0.4,0.55,0.7,0.85), buffet_lower (0.2,0.6)
#                              the finite differences: step, kind, and the stations of the unit pushes (the nose is always one)
#   buffet_dalpha (0.1 deg)    step of the incidence slope of the growth rate (the lift is held by the incidence); 0.05 deg gave
#                              0.04 per degree where the sweep has 0.11 to 0.24 (the roughness of the eigenvalue over a short step)
#   buffet_da_start (0.1 deg)  largest incidence step of the continuation from the design point at the start (upwards)
#   buffet_da (0.05 deg)       largest incidence step of the Newton continuation to the buffet point (section 68: a step of 0.1 deg down did not converge)
#   buffet_tol (0.002)         a trial may sit this far above the bound (the roughness of the eigenvalue)
#   buffet_restore (3e-4)      largest displacement (chords) of the first-order return to a violated bound in one iteration
#   buffet_rstep (1e-4)        while the bound is violated, the first trial of an iteration is not shorter than this
#   buffet_workers (0), buffet_wthreads (4)   worker processes for the finite differences, and the threads of each
#   buffet_probe (off)         on: before the step of an iteration is taken, the growth rate is evaluated on the iteration's own trial
#                              displacement (with its restoring part and the retraction onto the geometric bounds) scaled to `buffet_ph`
#                              chord (5e-4), at fixed incidence; where the gradient gives the change wrong by more than a quarter and
#                              more than `buffet_ptol` (0.002 U/c) it is corrected along that displacement and the direction is rebuilt
#                              (at most twice an iteration). Unsteady ledger sections 75 and 76.
#   buffet_scan (off)          on: a diagnostic. With the stored gradient of the start, the growth rate is evaluated along the bound's own
#                              field at +-1e-4, 2e-4, 5e-4 and 1e-3 chord (fixed incidence) and at incidence steps of +-0.01, 0.02, 0.05
#                              and 0.1 deg; the table is printed and the run ends (development notes section 75)
include(joinpath(@__DIR__, "buffet_eval.jl"))
using Distributed
BUF_MARGIN = num("buffet_margin", 0.5); BUF_MAX = num("buffet_max", 0.0); BUF_NEAR = num("buffet_near", 0.03); BUF_ACT = num("buffet_act", 0.01)
BUF_EVERY = Int(num("buffet_every", 5)); BUF_GEVERY = Int(num("buffet_gevery", 3)); BUF_H = num("buffet_h", 1e-3); BUF_DIFF = get(kv, "buffet_diff", "central")
BUF_DALPHA = num("buffet_dalpha", 0.1); BUF_DA = num("buffet_da", 0.05); BUF_TOL = num("buffet_tol", 0.002); BUF_RESTORE = num("buffet_restore", 3e-4)
BUF_SHIFTS = Tuple(parse.(Float64, split(get(kv, "buffet_st", "0.07"), ','))); BUF_BAND = (num("buffet_stmin", 0.04), num("buffet_stmax", 0.10))
BUF_UP = parse.(Float64, split(get(kv, "buffet_upper", "0.1,0.25,0.4,0.55,0.7,0.85"), ',')); BUF_LO = parse.(Float64, split(get(kv, "buffet_lower", "0.2,0.6"), ','))
BUF_W = Int(num("buffet_workers", 0)); BUF_WT = Int(num("buffet_wthreads", 4))
BUF_DIFF in ("central", "forward") || error("buffet_diff must be central or forward")
BUF_SCAN = get(kv, "buffet_scan", "off") == "on"
BUF_PROBE = get(kv, "buffet_probe", "off") == "on"; BUF_PH = num("buffet_ph", 5e-4); BUF_PTOL = num("buffet_ptol", 0.002)
"Probes made in this iteration."
const BUF_NPROBE = Ref(0)
"The buffet point of the current design: state xb at incidence alb, the pair (lam, v), growth rate sigma, Strouhal number st, lift cl;
age (accepted iterations since the value was computed), the shape gradient g of sigma at fixed incidence, its age gage, and the
incidence slope sa (per degree)."
const BUF = Ref{Any}(nothing)
"Predicted change of sigma per unit step size along this iteration's direction, and from its restoring displacement."
const BUF_PRED = Ref((0.0, 0.0, 0.0))
"The iteration the record belongs to (for the saved state)."
const BUF_IT = Ref(0)
"The direction, the restoring displacement and the node lengths of this iteration's step; whether the last trial asks for a new
direction (the bound refused it and the gradient was corrected); how many times in a row."
const BUF_STEP = Ref{Any}(nothing); const BUF_REDO = Ref(false); const BUF_NREDO = Ref(0)
BUF_DA0 = num("buffet_da_start", 0.1); BUF_RSTEP = num("buffet_rstep", 1e-4)
"The record is kept in opt/<tag>/buffet_state.jls (iteration, margin, record), so that a restart from that iteration does not repeat the continuation, the search and the gradient."
buffet_save() = (serialize(joinpath(OUT, "buffet_state.jls"), (; it=BUF_IT[], margin=BUF_MARGIN, B=BUF[])); nothing)
BUF_PROTO[] = (L0, REF)
if BUF_W > 0
    addprocs(BUF_W; exeflags=`--startup-file=no --threads=$BUF_WT --project=$(Base.active_project())`)
    let file = joinpath(@__DIR__, "buffet_eval.jl"), t = time()
        asyncmap(w -> (remotecall_fetch(Base.include, w, Main, file); remotecall_fetch(Core.eval, w, Main, :(buf_init($jobdir, $level, $BUF_WT)))), workers())
        say(@sprintf("   %d buffet workers with %d threads each loaded the job (%.0f s)", BUF_W, BUF_WT, time() - t))
    end
end
"Evaluate the tasks (argument tuples of buf_eval) on the workers, or one after another in this process."
buf_batch(tasks) = BUF_W > 0 ? pmap(t -> buf_eval(t...), tasks) : [buf_eval(t...) for t in tasks]
buf_search(nd, x0, mach, al0, alb) = buf_eval(nd, x0, mach, al0, alb, BUF_DA, nothing, nothing; shifts=BUF_SHIFTS, band=BUF_BAND, keep=true)
buf_line(r) = @sprintf("growth rate %+.5f U/c, St %.5f, C_L %.5f (%d Newton steps, pair %.0e, %.0f s)", r.sigma, r.st, r.cl, r.steps, r.rr, r.secs)

"The buffet point of the starting design: the flow by continuation in incidence from the trimmed design, the mode by a search."
function buffet_start!(L, x, alpha)
    BUF_IT[] = it0; file = joinpath(OUT, "buffet_state.jls")
    if isfile(file)
        S = deserialize(file)
        if S.it == it0 && S.margin == BUF_MARGIN && abs(S.B.alb - (alpha + BUF_MARGIN)) < 1e-6
            BUF[] = S.B
            say(@sprintf("   buffet point read from buffet_state.jls (iteration %d): growth rate %+.5f U/c, St %.5f at %.4f deg; bound %+.4f", it0, S.B.sigma, S.B.st, S.B.alb, BUF_MAX))
            return
        end
    end
    r = buf_eval(L.nodes, x, L.mach, alpha, alpha + BUF_MARGIN, BUF_DA0, nothing, nothing; shifts=BUF_SHIFTS, band=BUF_BAND, keep=true)
    r.ok || error("the buffet point of the starting design could not be computed: ", r.why)
    BUF[] = (xb=r.x, alb=alpha + BUF_MARGIN, lam=r.lam, v=r.v, sigma=r.sigma, st=r.st, cl=r.cl, age=0, g=nothing, gage=0, sa=NaN)
    say(@sprintf("   buffet point (design incidence %+.3f deg = %.4f deg): %s; bound %+.4f", BUF_MARGIN, alpha + BUF_MARGIN, buf_line(r), BUF_MAX))
    buffet_save()
end

"Shape gradient of the growth rate at fixed incidence (per unit surface length, on the push points), the measured derivatives per
chord of each unit push, the stations, and the incidence slope (per degree): finite differences of re-converged evaluations."
function buffet_gradient(L, gr, B, extra)
    kle = argmin(gr.x); n = length(gr.x)
    pick(xs, upper) = [argmin([(upper ? m >= kle : m <= kle) ? abs(gr.x[m] - xt) : Inf for m in 1:n]) for xt in xs]
    pts = unique(vcat(kle, pick(BUF_UP, true), pick(BUF_LO, false)))
    # raw fields (gradients per unit surface length) and the smooth displacement fields made from them, each of largest value one:
    # a unit push at each point, and the `extra` ones (the drag gradient at fixed lift: its field is the descent direction the
    # steps are made of; its largest displacement sat at the shock, between two points, where the pushes' model failed, 23 Nov)
    raws = Vector{Float64}[]; for m in pts; dlt = zeros(n); dlt[m] = 1 / gr.ds[m]; push!(raws, dlt); end
    for e in extra; f = smooth(e, gr); push!(raws, e ./ sum(gr.ds .* e .* f) .* maximum(abs, f)); end
    fields = map(raws) do r; f = smooth(r, gr); f ./ maximum(abs, f); end
    sg = BUF_DIFF == "central" ? (1.0, -1.0) : (1.0,)
    tasks = Any[(deform(L.nodes, (s * BUF_H) .* f .* gr.nx, (s * BUF_H) .* f .* gr.ny), B.xb, L.mach, B.alb, B.alb, BUF_DA, B.lam, B.v) for f in fields for s in sg]
    for s in sg; push!(tasks, (L.nodes, B.xb, L.mach, B.alb, B.alb + s * BUF_DALPHA, BUF_DA, B.lam, B.v)); end
    res = buf_batch(tasks); val(r) = r.ok ? r.sigma : NaN; ns = length(sg)
    diffq(k, h) = ns == 2 ? (val(res[2k-1]) - val(res[2k])) / (2h) : (val(res[k]) - B.sigma) / h
    D = [diffq(k, BUF_H) for k in eachindex(fields)]; sa = diffq(length(fields) + 1, BUF_DALPHA)
    for (k, r) in enumerate(res); r.ok || say("      (buffet difference ", k, ": ", r.why, ")"); end
    good = findall(isfinite, D); length(good) >= 3 || error("fewer than three of the buffet differences converged")
    isfinite(sa) || (sa = 0.0; say("      (the incidence slope of the growth rate did not converge: taken as zero)"))
    # g = sum c_i raw_i with sum ds g field_k = D_k for every measured field (for the pushes sum ds raw_i field_k is field_k at point i)
    A = [sum(gr.ds .* raws[i] .* fields[k]) for k in good, i in eachindex(raws)]; c = pinv(A; rtol=1e-2) * D[good]
    g = zeros(n); for (i, r) in enumerate(raws); g .+= c[i] .* r; end
# second round: the field the bound itself moves the outline along (the smooth field of its gradient at fixed lift) is
# measured as well, so that the return to the bound is taken on a measured slope and not on the model's own extrapolation
# (opt_l_oat_hold, 23 Nov: the return was a quarter of what the first round's gradient promised)
nres = length(res); secs = sum(r -> r.secs, res)
gF = .-g .+ (sa / gr.dLa) .* gr.sL; f2 = smooth(gF, gr); fld2 = f2 ./ maximum(abs, f2); r2 = gF ./ sum(gr.ds .* gF .* f2) .* maximum(abs, f2)
res2 = buf_batch(Any[(deform(L.nodes, (s * BUF_H) .* fld2 .* gr.nx, (s * BUF_H) .* fld2 .* gr.ny), B.xb, L.mach, B.alb, B.alb, BUF_DA, B.lam, B.v) for s in (1.0, -1.0)])
nres += 2; secs += sum(r -> r.secs, res2)
if all(r -> r.ok, res2)
    D2 = (res2[1].sigma - res2[2].sigma) / (2 * BUF_H); p2 = sum(gr.ds .* g .* fld2)
    push!(raws, r2); push!(fields, fld2); push!(D, D2); good = findall(isfinite, D)
    A = [sum(gr.ds .* raws[i] .* fields[k]) for k in good, i in eachindex(raws)]; c = pinv(A; rtol=1e-2) * D[good]
    g = zeros(n); for (i, r) in enumerate(raws); g .+= c[i] .* r; end
    say(@sprintf("      (along the bound's own field, at fixed incidence: the first round's gradient gave %+.2f U/c per chord, measured %+.2f; the gradient now reproduces it)", p2, D2))
else
    say("      (the two evaluations along the bound's own field did not converge: the first round's gradient is kept)")
end
say("      (growth rates of the incidence steps of ", BUF_DALPHA, " deg: ", join([@sprintf("%+.5f", val(r)) for r in res[end-ns+1:end]], ", "), "; at the buffet point ", @sprintf("%+.5f", B.sigma), ")")
    g, D[1:length(pts)], [gr.x[m] * (m >= kle ? 1 : -1) for m in pts], sa, nres, secs, D[length(pts)+1:end]
end

"""The bound's entry of `funcs` for this iteration (nothing while the design is far from the bound). The value is refreshed when
it is due (followed near the bound; searched afresh every `buffet_every` iterations far from it), the gradient when it is held.
In `funcs` the functional is F = -sigma with the lower bound -buffet_max; its gradient at fixed lift is
-g_sigma + (dsigma/dalpha) / (dC_L/dalpha) g_L (the incidence that restores the lift moves the buffet point with it)."""
function buffet_func!(L, x, alpha, gr, gdrag)
    B = BUF[]; near = B.sigma >= BUF_MAX - BUF_NEAR
    if B.age > 0 && (near || B.age >= BUF_EVERY)
        r = near ? buf_eval(L.nodes, B.xb, L.mach, B.alb, alpha + BUF_MARGIN, BUF_DA, B.lam, B.v; keep=true) : buf_search(L.nodes, B.xb, L.mach, B.alb, alpha + BUF_MARGIN)
        if !r.ok
            say("   buffet point: ", r.why, "; computed afresh from the design point")
            r = buf_search(L.nodes, x, L.mach, alpha, alpha + BUF_MARGIN)
            r.ok || error("the buffet point could not be computed: ", r.why)
        end
        abs(r.st - B.st) > 0.15 * B.st && say(@sprintf("   (buffet mode: the Strouhal number moved from %.4f to %.4f: another mode may have been taken)", B.st, r.st))
        B = merge(B, (xb=r.x, alb=alpha + BUF_MARGIN, lam=r.lam, v=r.v, sigma=r.sigma, st=r.st, cl=r.cl, age=0)); BUF[] = B
        say("   buffet point ", near ? "(followed): " : "(searched): ", buf_line(r))
    end
    BUF_PRED[] = (0.0, 0.0, 0.0); BUF_REDO[] = false
    B.sigma >= BUF_MAX - BUF_ACT || return nothing
    if B.g === nothing || B.gage >= BUF_GEVERY
        g, D, xs, sa, nev, secs, Dx = buffet_gradient(L, gr, B, [gdrag])
        B = merge(B, (g=g, gage=0, sa=sa, corr=zeros(length(g)))); BUF[] = B; buffet_save()
        say(@sprintf("      (along the drag's descent field, largest displacement one chord: %+.2f U/c per chord)", -Dx[1]))
        say(@sprintf("   buffet growth rate %+.5f (bound %+.4f): gradient from %d evaluations (%.0f s of computing); dsigma/dalpha %+.4f per deg; change per chord of a unit push at x/c (negative: lower surface) %s",
            B.sigma, BUF_MAX, nev, secs, sa, join([@sprintf("%+.3f: %+.2f", xs[k], D[k]) for k in eachindex(D)], ", ")))
    end
    BUF_SCAN && (buffet_scan(L, gr, B); say("END of the scan"); exit(0))
    gF = .-(B.g .+ buf_corr(B)) .+ (B.sa / gr.dLa) .* gr.sL
    value = -B.sigma; b = -BUF_MAX
    if value < b                                              # violated: the first-order return is limited to buffet_restore chord
        dF = smooth(gF, gr); unit = sum(gr.ds .* gF .* dF); value = max(value, b - BUF_RESTORE * unit / maximum(abs, dF))
    end
    (name="buffet growth rate", value=value, b=b, g=gF, margin=BUF_ACT)
end
"""Diagnostic (key buffet_scan): the growth rate along the bound's own field (the smooth field of the bound's gradient at fixed
lift; positive steps lower the growth rate to first order) at fixed incidence, and against the incidence, at several step sizes."""
function buffet_scan(L, gr, B)
    gF = .-(B.g .+ buf_corr(B)) .+ (B.sa / gr.dLa) .* gr.sL; f2 = smooth(gF, gr); fld = f2 ./ maximum(abs, f2)
    p = sum(gr.ds .* (B.g .+ buf_corr(B)) .* fld); hs = [1e-4, 2e-4, 5e-4, 1e-3]; das = [0.01, 0.02, 0.05, 0.1]
    tasks = Any[(deform(L.nodes, (s * h) .* fld .* gr.nx, (s * h) .* fld .* gr.ny), B.xb, L.mach, B.alb, B.alb, BUF_DA, B.lam, B.v) for h in hs for s in (1.0, -1.0)]
    for d in das, s in (1.0, -1.0); push!(tasks, (L.nodes, B.xb, L.mach, B.alb, B.alb + s * d, BUF_DA, B.lam, B.v)); end
    res = buf_batch(tasks); val(r) = r.ok ? r.sigma : NaN
    say(@sprintf("   scan at the buffet point (growth rate %+.5f U/c at %.4f deg); the stored gradient gives %+.2f U/c per chord along the bound's own field and %+.4f per deg", B.sigma, B.alb, p, B.sa))
    for (k, h) in enumerate(hs)
        a, b = val(res[2k-1]), val(res[2k])
        say(@sprintf("   scan field  step %.0e chord: plus %+.5f (change %+.5f, slope %+.2f per chord), minus %+.5f (change %+.5f, slope %+.2f); central slope %+.2f", h, a, a - B.sigma, (a - B.sigma) / h, b, b - B.sigma, (B.sigma - b) / h, (a - b) / (2h)))
    end
    for (k, d) in enumerate(das)
        a, b = val(res[2length(hs)+2k-1]), val(res[2length(hs)+2k])
        say(@sprintf("   scan incidence  step %.2f deg: plus %+.5f (change %+.5f, slope %+.4f per deg), minus %+.5f (change %+.5f, slope %+.4f); central slope %+.4f", d, a, a - B.sigma, (a - B.sigma) / d, b, b - B.sigma, (B.sigma - b) / d, (a - b) / (2d)))
    end
    for (k, r) in enumerate(res); r.ok || say("      (scan evaluation ", k, ": ", r.why, ")"); end
    say(@sprintf("   (%d evaluations, %.0f s of computing)", length(res), sum(r -> r.secs, res)))
end
"Record the predicted change of sigma along the direction d (per unit step size) and from the restoring displacement offs."
buffet_note!(fc, gr, d, offs) = (BUF_PRED[] = (-sum(gr.ds .* fc.g .* d), -sum(gr.ds .* fc.g .* offs), maximum(abs, offs)); BUF_STEP[] = (copy(d), copy(offs), copy(gr.ds)); nothing)
"The secant correction of the gradient (zero in records saved before it existed)."
buf_corr(B) = hasproperty(B, :corr) ? B.corr : zeros(length(B.g))

"""The buffet point of a trial design that has passed the other tests (`dragok`: its drag fell enough). Returns (ok, record,
restoring): ok false when the trial sits above the bound (or above the current value, when that is above the bound) by more
than `buffet_tol`, or its buffet point could not be computed; restoring true when the current design violates the bound and the
gradient predicts a return (the trial itself not above the current value by more than the tolerance), in which case it is accepted
whatever its drag. (First form: the trial had to MEASURE at least 0.3 of the predicted return. At the buffet point of
opt_l_oat_hold every trial read 0.003 to 0.006 above the prediction whatever its direction or size: the starting value sat in a
dip of the eigenvalue's roughness, which is 0.004 there, and single steps change the growth rate by 0.001 to 0.003. A noisy
bound is followed on the gradient, measured over steps of 1e-3 chord, and checked against the tolerance, set to the roughness.)"""
function buffet_trial(Lq, xq, a, dragok)
    B = BUF[]; viol = B.sigma > BUF_MAX + BUF_TOL; BUF_REDO[] = false
    (B.sigma >= BUF_MAX - BUF_NEAR) || return (true, nothing, false)
    (dragok || viol) || return (true, nothing, false)
    r = buf_eval(Lq.nodes, B.xb, Lq.mach, B.alb, Lq.alpha + BUF_MARGIN, BUF_DA, B.lam, B.v; keep=true)
    if !r.ok; say("         buffet point of the trial: ", r.why, "; shorter step"); return (false, nothing, false); end
    pred = a * BUF_PRED[][1] + BUF_PRED[][2] * (BUF_PRED[][3] > a ? a / BUF_PRED[][3] : 1.0)      # the restoring displacement is cut to the step
    say(@sprintf("         buffet point of the trial: %s; bound %+.4f; predicted change %+.5f, actual %+.5f", buf_line(r), BUF_MAX, pred, r.sigma - B.sigma))
    ok = r.sigma <= max(BUF_MAX, B.sigma) + BUF_TOL
    # secant correction: the trial measured the change of the growth rate along this step; where the gradient predicted it wrong by
    # more than the roughness, the gradient is corrected along the step so that it reproduces the measurement, and a refused trial
    # is followed by a new direction with the corrected gradient instead of a shorter step along the old one
    err = (r.sigma - B.sigma) - pred
    if B.g !== nothing && BUF_STEP[] !== nothing && abs(err) > 1.5 * BUF_TOL
        dd, oo, dss = BUF_STEP[]; s = a .* dd .+ (BUF_PRED[][3] > a ? (a / BUF_PRED[][3]) .* oo : oo)
        BUF[] = merge(B, (corr=buf_corr(B) .+ (err / sum(dss .* s .* s)) .* s,)); B = BUF[]; BUF_REDO[] = !ok
        say(@sprintf("         (the gradient of the growth rate is corrected along this step: it predicted %+.5f, the trial gave %+.5f)", pred, r.sigma - B.sigma))
    end
    ok || say("         the growth rate is above its bound; ", BUF_REDO[] ? "new direction" : "shorter step")
    (ok, (xb=r.x, alb=Lq.alpha + BUF_MARGIN, lam=r.lam, v=r.v, sigma=r.sigma, st=r.st, cl=r.cl, age=0), ok && viol && pred < 0)
end
"""The probe of an iteration's step (key buffet_probe): `move(at)` is the displacement of the first trial (size `at`, with the
restoring part and the retraction). The growth rate is evaluated at fixed incidence on that displacement scaled to `buffet_ph`
chord; the gradient is corrected along it where it gives the change wrong. Returns true when the direction is to be rebuilt."""
function buffet_probe!(L, gr, move, at)
    B = BUF[]; (BUF_PROBE && B.g !== nothing && BUF_NPROBE[] < 3) || return false
    vx, vy = move(at); k = BUF_PH / at; st = vx .* gr.nx .+ vy .* gr.ny
    r = buf_eval(deform(L.nodes, k .* vx, k .* vy), B.xb, L.mach, B.alb, B.alb, BUF_DA, B.lam, B.v)
    if !r.ok; say("   probe of the step: ", r.why, "; the gradient is kept"); return false; end
    BUF_NPROBE[] += 1; meas = (r.sigma - B.sigma) / k; pred = sum(gr.ds .* (B.g .+ buf_corr(B)) .* st)
    off = abs(meas - pred) * k > max(0.25 * abs(meas) * k, BUF_PTOL)
    say(@sprintf("   probe of the step (its displacement scaled to %.0e chord, fixed incidence): the gradient gives %+.5f U/c, measured %+.5f (%d Newton steps, %.0f s)%s", BUF_PH, pred * k, meas * k, r.steps, r.secs,
        off ? (BUF_NPROBE[] < 3 ? "; the gradient is corrected along it and the direction rebuilt" : "; third probe of the iteration: the gradient is corrected along it, the direction kept") : ""))
    off || return false
    BUF[] = merge(B, (corr=buf_corr(B) .+ ((meas - pred) / sum(gr.ds .* st .* st)) .* st,)); buffet_save()
    BUF_NPROBE[] < 3
end
"After an accepted step: the trial's record becomes the design's (or the record ages by one iteration)."
buffet_accept!(q, it) = (BUF_NREDO[] = 0; BUF_NPROBE[] = 0; B = BUF[]; BUF[] = q === nothing ? merge(B, (age=B.age + 1, gage=B.gage + 1)) : merge(B, q, (gage=B.gage + 1,)); BUF_IT[] = it; buffet_save())
buffet_violated() = BUF[].sigma > BUF_MAX + BUF_TOL
"""The first trial size of an iteration: while the bound is violated it is not below `buffet_rstep` (1e-4 chord). The step rule
follows the drag, and a step that returns to the bound does not lower the drag as its slope predicts, so the rule shrank the
steps to 3e-5 chord, where the change of the growth rate (5e-4) is inside the eigenvalue's roughness (opt_l_oat_hold, 23 Nov)."""
buffet_step(a) = buffet_violated() ? max(a, BUF_RSTEP) : a
buffet_columns() = string(",", BUF[].sigma, ",", BUF[].st, ",", BUF[].alb)
