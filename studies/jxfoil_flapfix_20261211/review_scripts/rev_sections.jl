# Reviewer's sections (11 Dec 2026), independent of the author's sample. Needs `using JXfoil`.
# A deterministic LCG (no Random dependency) so that two processes build the same cases.
mutable struct LCG; s::UInt64; end
nextu!(g::LCG) = (g.s = g.s * 0x5851f42d4c957f2d + 0x14057b7ef767814f; Float64(g.s >> 11) / 2.0^53)
unif!(g, a, b) = a + (b - a) * nextu!(g)

function coarse(af, m)                       # every k-th node, the ends and the leading edge kept
    n = length(af.x); ile = argmin(af.x)
    idx = sort(unique(vcat(1:max(1, div(n, m)):n, [ile, n])))
    Airfoil(af.name * "_coarse", af.x[idx], af.y[idx])
end
function perturbed(af, amp, seed)            # node noise of amplitude amp, ends fixed (an unsmooth polyline)
    g = LCG(seed); x = copy(af.x); y = copy(af.y); n = length(x); ile = argmin(x)
    for k in 2:n-1
        k == ile && continue
        y[k] += amp * (2nextu!(g) - 1)
    end
    Airfoil(af.name * "_noisy", x, y)
end
function rev_sections()
    s = Tuple{String,Airfoil}[]
    push!(s, ("n0006_n61", naca4_airfoil(6; n = 61)))
    push!(s, ("n6409", naca4_airfoil(6409)))
    push!(s, ("n2415_n101", naca4_airfoil(2415; n = 101)))
    push!(s, ("n0024", naca4_airfoil(24)))
    push!(s, ("n23012", xfoil_naca5_airfoil(23012)))
    push!(s, ("n4412_rep120", repanel_airfoil(naca4_airfoil(4412); npan = 120)))
    push!(s, ("n2412_noisy", perturbed(naca4_airfoil(2412), 2e-4, 0x1234)))
    push!(s, ("n4412_coarse25", coarse(naca4_airfoil(4412), 25)))
    push!(s, ("n0012_coarse15", coarse(naca4_airfoil(12), 15)))
    push!(s, ("n2412_gap1pc", set_te_gap(naca4_airfoil(2412), 0.01)))
    s
end
