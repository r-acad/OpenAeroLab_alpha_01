using Test
# Several elements: outlines, the mixed mesh, its pressure solver, the sweep of angles (mesh_triangles.jl, mesh_elements.jl, mesh_hybrid.jl, linsolve_amg.jl, elements.jl). CPU, about three minutes with 8 threads:
# the sweep takes 60 steps an angle; with FULL=1 it goes on to the steady rule (about seven minutes more).
#   julia --startup-file=no --threads=8 --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_elements.jl
using LinearAlgebra
const SOLVER = get(ENV, "SOLVER", normpath(joinpath("<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE/el1", "solvers", "pbcav_s1030")))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl"))
using .PBCav
const P = PBCav
const E = P.ElementMesh
const T = P.Triangles
area(X, Y) = sum(X[i]*Y[mod1(i + 1, end)] - X[mod1(i + 1, end)]*Y[i] for i in eachindex(X))/2
"A NACA four-digit section of chord c, from the lower corner of its thick trailing edge round the nose to the upper one."
function naca(m, p, t, c; n=60)
    x = [(1 - cospi(k/n))/2 for k in 0:n]; yt = [5t*(0.2969sqrt(s) - 0.1260s - 0.3516s^2 + 0.2843s^3 - 0.1015s^4) for s in x]
    yc = [m == 0 ? 0.0 : s < p ? m/p^2*(2p*s - s^2) : m/(1 - p)^2*(1 - 2p + 2p*s - s^2) for s in x]
    c .* [reverse(x); x[2:end]], c .* [reverse(yc .- yt); (yc .+ yt)[2:end]]
end
const MAIN = P.element_outline(naca(0.02, 0.4, 0.12, 1.0)...; tol=2e-5)
const FLAP = P.element_outline(naca(0.0, 0.4, 0.12, 0.3)...; tol=2e-5)
two(deg; gap=0.02, overlap=0.01) = [MAIN, P.in_slot(FLAP, P.trailing_edge(MAIN), deg, gap, overlap)]
const SLAT = P.element_outline(naca(0.08, 0.4, 0.12, 0.15)...; tol=2e-5)
three(turn; gap=0.015, overlap=0.01) = [P.ahead_of(SLAT, MAIN, turn, gap, overlap); two(30.0)]

const B = P.elements_mesh(two(20.0); fine=0.5, R=20.0)
const M = P.build_faces(B)
function laplace(m, g)
    s = P.FaceSystem(m); for f in 1:m.nf; a = Int(m.own[f]); b = Int(m.nei[f]); k = m.fa[f]*g((m.xc[a] + m.xc[b])/2, (m.yc[a] + m.yc[b])/2); s.upper[f] = -k; s.lower[f] = -k; s.diag[a] += k; s.diag[b] += k; end
    for q in m.dirichlet; c = Int(m.bown[q]); s.diag[c] += m.ba[q]*g(m.xc[c], m.yc[c]); end; s
end
function pcg(h, s, m)
    A = P.facesys_hcsr(s, m); r = [sinpi(7m.xc[c])*m.vol[c] for c in 1:m.nc]; z = zero(r); P.mg_vcycle!(z, h, r); p = copy(z); rz = dot(r, z); n = 0; r0 = norm(r)
    while norm(r) > 1e-8r0 && n < 100; Ap = P.hmatvec(A, p); a = rz/dot(p, Ap); r .-= a .* Ap; P.mg_vcycle!(z, h, r); rn = dot(r, z); p .= z .+ (rn/rz) .* p; rz = rn; n += 1; end; n
end
@testset "several elements: the pressure solver" begin
    rel(a, b) = maximum(abs, a .- b)/maximum(abs, b); s1 = laplace(M, (x, y) -> 1.0); s2 = laplace(M, (x, y) -> 1 + 0.9sin(3x)*cos(5y)); h = P.build_pressure_mg(s1, M; plan=true)
    n1 = pcg(h, s1, M); P.mg_refresh!(h, s2); n2 = pcg(h, s2, M); n3 = pcg(P.build_pressure_mg(s2, M), s2, M); println("  iterations: ", n1, "; other couplings, refreshed ", n2, ", built anew ", n3)
    @test n1 <= 25 && n2 <= 25 && n3 <= 25
    # the refreshed operators are the products with the kept interpolation, and the coarsest inverse is that of the last
    A = P.facesys_hcsr(s2, M)
    for (k, L) in enumerate(h.levels)
        @test rel(Array(L.val), A.val) < 1e-12
        L.coarse === :dense && (@test opnorm(Matrix(L.Minv)*P.hdense(A) - I, 1) < 1e-8; break)
        p = P.HCSR(L.n, h.levels[k+1].n, Int.(L.Pptr), Int.(L.Pcol), Array(L.Pval)); A = P.hsym_drop(P.hmul(P.hmul(P.htranspose(p), A), p))
    end
end

