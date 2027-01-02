# Wall-modelled turbulent channel at friction Reynolds number 2000 on the CPU octree D3Q19 solver: a check of the
# wall function in its intended regime (first cell in the log layer), against the log law and the bulk velocity of
# the direct simulation at this Reynolds number.
#   from the repository folder:  julia --project=src/octree_q19 --threads=12 Validation/lattice_boltzmann/octree_channel_wall_function/setup/channel.jl <on|off> <output name> [steps] [cells in half the width]
# Periodic in x (flow), slip faces in y (with both directions periodic the generator leaves fluid behind the plates),
# plates at z = +-H as STL slabs, one level, driven by a body force u_tau^2 / H.
# Writes the history (bulk velocity, wall friction against the body force, modelled friction velocity) and the mean
# velocity profile of the second half of the run.
using OctreeQ19, Printf, Random, Statistics
const G = OctreeQ19
on = get(ARGS, 1, "on") == "on"; out = ARGS[2]
steps = parse(Int, get(ARGS, 3, "120000")); H = parse(Float64, get(ARGS, 4, "20"))
retau = 2000.0; ut = 0.0025; nu = ut * H / retau; Fx = ut^2 / H
Lx = 2 * round(Int, 3.2H); Ly = 2 * round(Int, 1.6H); pad = 8; Lz = 2 * round(Int, H) + 2pad
zc = Lz / 2
function box_tris(lo, hi)
    v = [(x, y, z) for z in (lo[3], hi[3]) for y in (lo[2], hi[2]) for x in (lo[1], hi[1])]
    faces = ((1, 3, 7, 5), (2, 6, 8, 4), (1, 5, 6, 2), (3, 4, 8, 7), (1, 2, 4, 3), (5, 7, 8, 6))
    tri = G.Tri[]
    for f in faces; push!(tri, (v[f[1]], v[f[2]], v[f[3]])); push!(tri, (v[f[1]], v[f[3]], v[f[4]])); end
    tri
end
tri = vcat(box_tris((-Lx, -4Ly, zc + H), (2Lx, 4Ly, zc + H + 8Lz)), box_tris((-Lx, -4Ly, zc - H - 8Lz), (2Lx, 4Ly, zc - H)))
spec = G.MeshSpec(domain=(Float64(Lx), Float64(Ly), Float64(Lz)), periodic=(true, false, false), levels=1, dx_finest=1.0,
                  faces=(:periodic, :periodic, :slip, :slip, :slip, :slip))
mesh = G.generate(tri, spec)
cfg = G.test_case_config(spec; nu_lattice=nu, u_lattice=0.05, hrr_sigma=0.98, sgs=:wale, precision=Float32, body_force=(Fx, 0.0, 0.0),
                         walls=G.WallSpec(wall_function=on, sampling=:normal_1))
st = G.State(mesh, cfg, Float32)
Lv = mesh.levels[1]; S = st.levels[1]
nfluid = mesh.counts["fluid_total"]
nfluid == Lx * Ly * 2 * round(Int, H) || error("the fluid is not the channel alone: $nfluid cells")
@printf("channel Re_tau %.0f: H %.0f cells, domain %d x %d x %d, %d fluid cells, nu %.3e, force %.3e, wall function %s, first cell y+ %.0f, %d steps, %d threads\n",
        retau, H, Lx, Ly, Lz, nfluid, nu, Fx, on, 0.5 * ut / nu, steps, Threads.nthreads())
# start: the log-law profile with a set of sinusoidal disturbances of a tenth of the bulk speed
Random.seed!(11)
modes = [(rand(1:4), rand(1:3), rand(1:3), 2pi * rand(), 2pi * rand(), 2pi * rand()) for _ in 1:24]
uplus(yp) = yp < 11 ? yp : log(yp) / 0.41 + 5.2
G.initialise!(st, function (p)
    y = H - abs(p[3] - zc); y <= 0 && return (1.0, 0.0, 0.0, 0.0)
    u = ut * uplus(y * ut / nu); v = 0.0; w = 0.0; du = 0.0
    env = sin(pi * y / (2H))^2
    for (kx, ky, kz, a, b, c) in modes
        ph = 2pi * kx * p[1] / Lx + a; qh = 2pi * ky * p[2] / Ly + b; rh = pi * kz * (p[3] - zc) / H + c
        du += sin(ph) * cos(qh) * sin(rh); v += cos(ph) * sin(qh) * sin(rh); w += sin(ph) * sin(qh) * cos(rh)
    end
    (1.0, u + 0.004 * env * du, 0.004 * env * v, 0.004 * env * w)
end)
nz = Lz; sumu = zeros(nz); cnt = zeros(Int, nz); nprof = 0
layer(o, k) = Int(Lv.origin[3, o]) + G.slot_offset(k)[3] + 1
function sample!(accumulate::Bool)
    ub = 0.0; ke = 0.0
    for o in S.real_octs, k in 1:8
        Lv.kind[k, o] == G.K_FLUID || continue
        ux = Float64(S.u[k, 1, o]); ub += ux
        ke += Float64(S.u[k, 2, o])^2 + Float64(S.u[k, 3, o])^2
        accumulate && (sumu[layer(o, k)] += ux; cnt[layer(o, k)] += 1)
    end
    ub / nfluid, sqrt(ke / nfluid)
end
wall = on ? [ci for ci in eachindex(Lv.cut_slot) if !(S.wm_n[1, ci] == 0 && S.wm_n[2, ci] == 0 && S.wm_n[3, ci] == 0)] : Int[]
io = open(out * "_history.csv", "w"); println(io, "step,u_bulk,u_bulk_plus,cross_rms_over_utau,friction_over_body,model_utau_over_utau")
t0 = time()
for s in 1:steps
    rec = s % 500 == 0
    G.advance!(st; collect=rec)
    if rec
        ub, cross = sample!(s > steps ÷ 2 && s % 1000 == 0)
        s > steps ÷ 2 && s % 1000 == 0 && (global nprof += 1)
        ratio = st.forces[1] / (Fx * nfluid)
        mut = on ? sqrt(mean(Float64(S.tau_w[ci])^2 for ci in wall)) / ut : NaN
        println(io, join((s, ub, ub / ut, cross / ut, ratio, mut), ",")); flush(io)
        s % 5000 == 0 && (@printf("step %6d: U_bulk+ %.2f, cross-stream rms / u_tau %.2f, wall friction / body force %.3f, modelled u_tau / u_tau %.3f, %.1f MLUPS\n",
                                  s, ub / ut, cross / ut, ratio, mut, s * nfluid / (time() - t0) / 1e6); flush(stdout))
        rmin, rmax, umax = G.state_extrema(st)
        (isfinite(umax) && umax < 0.4) || (println("unstable at step $s"); break)
    end
end
close(io)
open(out * "_profile.csv", "w") do io2
    println(io2, "y_cells,y_plus,u_plus,log_law")
    for z in 1:nz
        cnt[z] == 0 && continue
        y = H - abs(z - 0.5 - zc); y > 0 || continue
        yp = y * ut / nu
        println(io2, join((y, yp, sumu[z] / cnt[z] / ut, log(yp) / 0.41 + 5.2), ","))
    end
end
@printf("done: %d profile samples, files %s_history.csv and %s_profile.csv\n", nprof, out, out)
