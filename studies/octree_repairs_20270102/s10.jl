# Rules S10a, b, c, e: the stress across a change of cell size. usage: julia -t N --project=<tree>/src/octree_q19 s10.jl a|b|c|e <folder for the fields of c> <name of this version>
# a is the reviewer's calculation o8 (plane shear through two seams, Smagorinsky), b the same without eddy viscosity near relaxation time 1.
using OctreeQ19, Printf, Serialization
const G = OctreeQ19
with(cfg, num) = G.CaseConfig((f === :numerics ? num : getfield(cfg, f) for f in fieldnames(G.CaseConfig))...)

"Steady plane shear in z, fine cells in the middle; the stress of the fine region over that of the coarse one below and above."
function shear(nut_f, nu_f; U=0.05, n=32, steps=10000)
    spec = G.MeshSpec(domain=(16.0, 16.0, Float64(n)), periodic=(true, true, false), levels=2, dx_finest=1.0, band_fine=4, band=3,
                      faces=(:periodic, :periodic, :periodic, :periodic, :noslip, :freestream), regions=[G.Region(:box, 2; lo=(0.0, 0.0, 8.0), hi=(16.0, 16.0, 24.0))])
    mesh = G.generate(G.Tri[], spec)
    zf = sort(unique([G.slot_centre(mesh.levels[2], G.slot_id(c, o))[3] for o in 1:size(mesh.levels[2].kind, 2) for c in 1:8 if mesh.levels[2].kind[c, o] == G.K_FLUID]))
    z1 = zf[1] - 0.5; z2 = zf[end] + 0.5; top = n + 1.0; nc = z1 + top - z2; nf = z2 - z1
    gf = U / top; gc = gf
    for _ in 1:300
        a = nut_f / gf; s = (nu_f + nut_f) * gf
        gc = nut_f == 0 ? gf : (-nu_f + sqrt(nu_f^2 + 16a * s)) / (8a)
        gf *= U / (gc * nc + gf * nf)
    end
    a = nut_f / gf
    c0 = G.test_case_config(spec; nu_lattice=nu_f, u_lattice=U, precision=Float64)
    cfg = with(c0, G.Numerics(hrr_sigma=1.0, sgs=nut_f == 0 ? :none : :smagorinsky, u_lattice=U, c_smagorinsky=sqrt(a)))
    st = G.State(mesh, cfg, Float64); st.u_inlet = U
    G.initialise!(st, p -> (1.0, p[3] < z1 ? gc * p[3] : p[3] < z2 ? gc * z1 + gf * (p[3] - z1) : U - gc * (top - p[3]), 0.0, 0.0))
    function u(l, z); Lv = mesh.levels[l]; for o in st.levels[l].real_octs, c in 1:8; Lv.kind[c, o] == G.K_FLUID && abs(G.slot_centre(Lv, G.slot_id(c, o))[3] - z) < 1e-9 && return st.levels[l].u[c, 1, o]; end; NaN; end
    slopes() = ((u(1, 5.0) - u(1, 3.0)) / 2, (u(2, 19.5) - u(2, 12.5)) / 7, (u(1, 29.0) - u(1, 27.0)) / 2)
    old = slopes()
    for s in 1:steps; G.advance!(st); s == steps - steps ÷ 10 && (old = slopes()); end
    g1, g2, g3 = slopes(); tau(g, d) = (nu_f + a * d^2 * g) * g
    @printf("nu %.4f, nu_t %.4f in the fine cells, relaxation times %.3f fine, %.3f coarse (without eddies): stress fine / coarse %.4f below, %.4f above; slopes over exact %.4f %.4f %.4f; still moving by %.1e\n",
        nu_f, nut_f, 3nu_f + 0.5, 1.5nu_f + 0.5, tau(g2, 1) / tau(g1, 2), tau(g2, 1) / tau(g3, 2), g1 / gc, g2 / gf, g3 / gc, maximum(abs, (g1, g2, g3) ./ old .- 1))
    max(abs(tau(g2, 1) / tau(g1, 2) - 1), abs(tau(g2, 1) / tau(g3, 2) - 1))
end

"Eddies carried by a stream through a periodic box; `half`: fine cells in the half x > n/2 only, else everywhere. Returns the velocities of the fine half at the cell centres."
function eddies(half::Bool; n=64, U=0.05, amp=0.3, tau=0.502)
    regions = half ? [G.Region(:box, 2; lo=(n / 2, 0.0, 0.0), hi=(Float64(n), Float64(n), Float64(n)))] : [G.Region(:box, 2; lo=(0.0, 0.0, 0.0), hi=(Float64(n), Float64(n), Float64(n)))]
    spec = G.MeshSpec(domain=(Float64(n), Float64(n), Float64(n)), periodic=(true, true, true), levels=2, dx_finest=1.0, band_fine=4, band=3, regions=regions)
    mesh = G.generate(G.Tri[], spec)
    c0 = G.test_case_config(spec; nu_lattice=(tau - 0.5) / 3, u_lattice=U, precision=Float64)
    st = G.State(mesh, with(c0, G.Numerics(hrr_sigma=0.98, sgs=:wale, u_lattice=U)), Float64)
    # the curl of a vector potential of 60 waves with 2 to 6 periods per side; a fixed row of numbers in place of chance
    waves = NTuple{7,Float64}[]; x = 0.37
    next() = (x = mod(x * 997.0 + 0.1234567, 1.0); x)
    while length(waves) < 60
        k = ntuple(_ -> round(Int, 12next() - 6), 3); 4 <= sum(abs2, k) <= 36 || continue
        push!(waves, ((2π / n) .* Float64.(k)..., 2next() - 1, 2next() - 1, 2next() - 1, 2π * next()))
    end
    function curl(p)
        v = (0.0, 0.0, 0.0)
        for (kx, ky, kz, ax, ay, az, ph) in waves
            s = -sin(kx * p[1] + ky * p[2] + kz * p[3] + ph) / sqrt(kx^2 + ky^2 + kz^2)
            v = v .+ s .* (ky * az - kz * ay, kz * ax - kx * az, kx * ay - ky * ax)
        end
        v
    end
    pts = [(i + 0.5, j + 0.5, k + 0.5) for i in 0:4:n-1, j in 0:4:n-1, k in 0:4:n-1]; f = amp * U / sqrt(sum(p -> sum(abs2, curl(p)), pts) / length(pts) / 3)
    G.initialise!(st, p -> (w = f .* curl(p); (1.0, U + w[1], w[2], w[3])))
    steps = round(Int, n / U / 2)
    for _ in 1:steps; G.advance!(st); end
    out = Dict{NTuple{3,Float64},NTuple{3,Float64}}(); Lv = mesh.levels[2]
    for o in st.levels[2].real_octs, c in 1:8
        Lv.kind[c, o] == G.K_FLUID || continue
        q = G.slot_centre(Lv, G.slot_id(c, o)); q[1] > n / 2 && (out[q] = (st.levels[2].u[c, 1, o], st.levels[2].u[c, 2, o], st.levels[2].u[c, 3, o]))
    end
    println("eddies, fine cells $(half ? "in one half" : "everywhere"): $steps coarse steps, fluid cells $([count(==(G.K_FLUID), L.kind) for L in mesh.levels]), $(length(out)) points kept")
    out
end

what, folder, name = ARGS[1], ARGS[2], ARGS[3]; mkpath(folder)
if what == "a"
    e = [shear(nt, 0.002) for nt in (0.01, 0.03)]; println("S10a $name: largest difference from 1: ", round(maximum(e); digits=4), maximum(e) <= 0.02 ? " met" : " not met")
elseif what == "b"
    e = [shear(0.0, t; steps=3000) for t in vcat([2(tc - 0.5) / 3 for tc in (0.96, 1.0, 1.04)], [(tf - 0.5) / 3 for tf in (0.96, 1.0, 1.04)])]; println("S10b $name: largest difference from 1: ", round(maximum(e); digits=4), maximum(e) <= 0.01 ? " met" : " not met")
elseif what == "c"
    ref = joinpath(folder, "eddies_reference.bin"); isfile(ref) || serialize(ref, eddies(false))
    r = deserialize(ref); u = eddies(true); ks = intersect(keys(r), keys(u)); U = 0.05
    rms(f) = sqrt(sum(f, ks) / length(ks) / 3) / U
    mean(v) = ntuple(a -> sum(k -> v[k][a], ks) / length(ks), 3); mu = mean(u); mr = mean(r)
    for (lo, hi) in ((32, 64), (32, 40), (40, 56), (56, 64))
        kk = [k for k in ks if lo < k[1] < hi]; @printf("   x %d to %d: rms error %.5f of the stream\n", lo, hi, sqrt(sum(k -> sum(abs2, u[k] .- r[k]), kk) / length(kk) / 3) / U)
    end
    @printf("S10c %s: %d points, rms error of the velocity %.6f of the stream; energy of the eddies over the reference's %.5f (rms of the eddies now %.5f)\n", name, length(ks), rms(k -> sum(abs2, u[k] .- r[k])),
        sum(k -> sum(abs2, u[k] .- mu), ks) / sum(k -> sum(abs2, r[k] .- mr), ks), rms(k -> sum(abs2, r[k] .- mr)))
else
    include(joinpath(ENV["LUDWIG_PRIVATE_ROOT"], "TEMP_DELETEABLE", "oq2", "tools", "tests", "q19_octree_geometry_helpers.jl"))
    spec = G.MeshSpec(domain=(128.0, 96.0, 96.0), levels=3, dx_finest=1.0, band_fine=4, band=3, faces=(:inlet, :outlet, :freestream, :freestream, :freestream, :freestream))
    tris = [ntuple(i -> t[i] .+ (48.0, 48.0, 48.0), 3) for t in sphere_tris(16, 32; r=12.0)]
    c0 = G.test_case_config(spec; nu_lattice=0.001, u_lattice=0.08, precision=Float32)
    st = G.State(G.generate(tris, spec), with(c0, G.Numerics(hrr_sigma=0.98, sgs=:wale, u_lattice=0.08)), Float32); G.initialise_uniform!(st, 1.0, 0.08, 0.0, 0.0)
    for _ in 1:20; G.advance!(st); end
    t = [@elapsed(for _ in 1:20; G.advance!(st); end) / 20 for _ in 1:5]; al = @allocated G.advance!(st)
    @printf("S10e %s: %d threads, %.3f ms per coarse step (best of five), %d bytes allocated in a step\n", name, Threads.nthreads(), 1000minimum(t), al)
end
