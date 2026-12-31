# Does the full-inverse design deliver the speed it is asked for? For three sections: the session's speed changed by a smooth
# bump, the new section made (inverse_airfoil!), and JXfoil's panel solution on the new section's own points compared with
# the speed the session says the new section has. The comparison is made against the arc length (the panel solution keeps the
# section's points; the session's speed is interpolated to them) and leaves out the four points next to each end of the
# outline: at the trailing edge the mapping's speed is zero by construction (a corner of finite angle), the panel method's
# node value is not. The same measure on the starting section is the base line (what the two methods differ by on any section).
# Also printed: asked minus realisable (the change that the three integral constraints of a closed section with a speed of 1
# far away force on any asked speed) and realisable minus the new section's speed (the trailing-edge gap condition, EXEC).
# Writes mdes/check_<tag>.txt for the picture.
#   julia --startup-file=no --project=<worktree JXfoil> mdes_check.jl [full_inverse.jl, if the package does not have it yet]
using JXfoil, Printf
isdefined(JXfoil, :full_inverse) || Base.include(JXfoil, ARGS[1])
const J = JXfoil
here = @__DIR__
bump(s, q) = [q[i] * (1 + (q[i] > 0 ? 0.05 * exp(-((s[i] - 0.25) / 0.08)^2) : 0.0)) for i in eachindex(q)]
aft(s, q) = [q[i] * (1 - (q[i] < 0 ? 0.04 * exp(-((s[i] - 0.85) / 0.06)^2) : 0.0)) for i in eachindex(q)]
lin(st, s, q) = (i = clamp(searchsortedlast(s, st), 1, length(s) - 1); q[i] + (q[i + 1] - q[i]) * (st - s[i]) / (s[i + 1] - s[i]))
rms(d) = sqrt(sum(abs2, d) / length(d))
function panel_gap(sec, alpha, sm, qm)                   # panel speed minus the session's, at the panel solution's points
    r = solve_inviscid_case(sec, alpha; repanel = false)
    sp = vcat(0.0, cumsum(hypot.(diff(r.xnode), diff(r.ynode)))); sp ./= sp[end]
    d = [r.qnode[i] - lin(sp[i], sm, qm) for i in eachindex(sp)]
    return r, sp, d
end
for (tag, sec, alpha, f) in (("4412_bump", "sections/n4412jx.dat", 2.0, bump), ("c9_aft", "sections/c9.dat", 3.0, aft), ("n66_bump", "sections/n66.dat", 2.0, bump))
    af = load_airfoil(joinpath(here, sec)); m = J.full_inverse(af; alpha = alpha)
    s0 = copy(m.s); q0 = copy(m.q); x0 = copy(m.x); y0 = copy(m.y); cl0 = m.cl
    a0 = Airfoil(af.name, x0, y0)                                            # the starting section on the session's own points
    r0, sp0, d0 = panel_gap(a0, alpha, s0, q0)
    qa = f(m.s, m.q); J.set_inverse_speed!(m, qa); qr = copy(m.q)             # asked, and what a closed section can give
    a = J.inverse_airfoil!(m); qn = copy(m.q); sn = copy(m.s)
    r, sp, d = panel_gap(a, alpha, sn, qn)
    length(r.qnode) == m.nc || error("the panel solution dropped points")
    k = 5:(m.nc - 4)
    @printf("%-10s start: mapping C_L %.5f, panel C_L %.5f (%+.2f %%), panel minus mapping speed rms %.2e largest %.2e\n", tag, cl0, r0.cl, 100 * (r0.cl / cl0 - 1), rms(d0[k]), maximum(abs.(d0[k])))
    @printf("           new:   mapping C_L %.5f, panel C_L %.5f (%+.2f %%), panel minus mapping speed rms %.2e largest %.2e; C_M %.5f against %.5f\n", m.cl, r.cl, 100 * (r.cl / m.cl - 1), rms(d[k]), maximum(abs.(d[k])), m.cm, r.cm_c4)
    @printf("           asked change: largest %.2e; asked minus realisable: largest %.2e rms %.2e; realisable minus the new section's: largest %.2e rms %.2e; largest outline change %.2e chord\n",
            maximum(abs.(qa .- q0)), maximum(abs.(qa .- qr)), rms(qa .- qr), maximum(abs.(qr .- qn)), rms(qr .- qn), maximum(hypot.(a.x .- x0, a.y .- y0)))
    open(joinpath(here, "mdes", "check_$tag.txt"), "w") do io
        println(io, "# s_old q_old x_old y_old | s_new q_asked q_realisable q_mapping_new q_panel_new x_new y_new")
        for i in 1:m.nc; @printf(io, "%.7f %.7f %.7f %.7f %.7f %.7f %.7f %.7f %.7f %.7f %.7f\n", s0[i], q0[i], x0[i], y0[i], sn[i], qa[i], qr[i], qn[i], r.qnode[i], a.x[i], a.y[i]); end
    end
end
