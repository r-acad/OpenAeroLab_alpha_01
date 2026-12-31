# The steady driver's two replacements of the reconstruction gradient (drive_case.jl RECON_GRAD=central and unweighted, development notes
# sections 123-124), copied here because the driver cannot be included. Used by newton_run.jl and spectrum_run.jl under their
# opt-in key grad= (10 Dec 2026, ledger section 146); without the key neither tool calls them. Include after exact_lin.jl (needs M).

"RECON_GRAD=central: the structured-mesh gradient g . (d_E - d_W) = q_E - q_W, g . (d_N - d_S) = q_N - q_S."
function central_gradient!(s)
    geo = M._AIRFOIL_MUSCL[s].geometry; W = geo.weights; D = geo.displacements; R = eltype(W)
    for j in axes(W, 2), i in axes(W, 1)
        ex = Float64(D[i, j, 1, 2]) - Float64(D[i, j, 1, 1]); ey = Float64(D[i, j, 2, 2]) - Float64(D[i, j, 2, 1])
        nx = Float64(D[i, j, 1, 4]) - Float64(D[i, j, 1, 3]); ny = Float64(D[i, j, 2, 4]) - Float64(D[i, j, 2, 3]); dt = ex * ny - ey * nx
        isfinite(dt) && dt != 0 || error("central_gradient!: degenerate stencil at cell ($i,$j)")
        for f in 1:4
            sg = isodd(f) ? -1.0 : 1.0
            W[i, j, 1, f] = R(f <= 2 ? sg * ny / dt : -sg * ey / dt); W[i, j, 2, f] = R(f <= 2 ? -sg * nx / dt : sg * ex / dt)
        end
        m11 = sum(Float64(W[i, j, 1, f]) * Float64(D[i, j, 1, f]) for f in 1:4); m12 = sum(Float64(W[i, j, 1, f]) * Float64(D[i, j, 2, f]) for f in 1:4)
        m21 = sum(Float64(W[i, j, 2, f]) * Float64(D[i, j, 1, f]) for f in 1:4); m22 = sum(Float64(W[i, j, 2, f]) * Float64(D[i, j, 2, f]) for f in 1:4)
        max(abs(m11 - 1), abs(m12), abs(m21), abs(m22 - 1)) < 1e-8 || error("central_gradient!: moment check failed at cell ($i,$j)")
    end
    println("reconstruction gradient: central (grad=central), ", size(W, 1), " x ", size(W, 2), " cells"); flush(stdout)
end

"RECON_GRAD=unweighted: the least-squares fit over the same face neighbours with unit weights; neighbours the solver leaves out stay out."
function unweighted_gradient!(s)
    geo = M._AIRFOIL_MUSCL[s].geometry; W = geo.weights; D = geo.displacements; R = eltype(W); nout = 0
    for j in axes(W, 2), i in axes(W, 1)
        use = ntuple(f -> !(W[i, j, 1, f] == 0 && W[i, j, 2, f] == 0), 4); nout += 4 - count(use)
        dx = ntuple(f -> Float64(D[i, j, 1, f]), 4); dy = ntuple(f -> Float64(D[i, j, 2, f]), 4)
        a11 = sum(use[f] ? dx[f] * dx[f] : 0.0 for f in 1:4); a12 = sum(use[f] ? dx[f] * dy[f] : 0.0 for f in 1:4)
        a22 = sum(use[f] ? dy[f] * dy[f] : 0.0 for f in 1:4); dt = a11 * a22 - a12 * a12
        isfinite(dt) && dt > 0 || error("unweighted_gradient!: degenerate stencil at cell ($i,$j)")
        for f in 1:4
            W[i, j, 1, f] = R(use[f] ? (a22 * dx[f] - a12 * dy[f]) / dt : 0.0); W[i, j, 2, f] = R(use[f] ? (a11 * dy[f] - a12 * dx[f]) / dt : 0.0)
        end
        m11 = sum(Float64(W[i, j, 1, f]) * dx[f] for f in 1:4); m12 = sum(Float64(W[i, j, 1, f]) * dy[f] for f in 1:4)
        m21 = sum(Float64(W[i, j, 2, f]) * dx[f] for f in 1:4); m22 = sum(Float64(W[i, j, 2, f]) * dy[f] for f in 1:4)
        max(abs(m11 - 1), abs(m12), abs(m21), abs(m22 - 1)) < 1e-8 || error("unweighted_gradient!: moment check failed at cell ($i,$j)")
    end
    println("reconstruction gradient: unweighted least squares (grad=unweighted), ", size(W, 1), " x ", size(W, 2), " cells; neighbours left out: ", nout); flush(stdout)
end

"Apply the gradient named `g` (lsq: the solver's own, nothing done)."
function apply_grad!(s, g::AbstractString)
    g == "lsq" && return
    g == "central" ? central_gradient!(s) : g == "unweighted" ? unweighted_gradient!(s) : error("grad must be lsq, central or unweighted")
end
