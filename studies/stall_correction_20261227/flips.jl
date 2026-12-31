# flips.jl: the second review's drv.jl, kept: how many cells change a1 from step to step (last 10 steps), on the design mesh coarsened `drop` times, processor
# drv.jl <solver folder> <section|naca0012> <Re> <drop> <wall cap> <start: fresh|chain> <separation> <angle> ... : steady CPU runs on the study's mesh coarsened `drop` times
const SOLVER = ARGS[1]; include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); using .PBCav; const P = PBCav; using Printf, SHA
const SEC = "<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/validation/stall_correction_20261227/sections"
const TRIP = get(ENV, "TRIP", "0.01,0.01"); const HIST = haskey(ENV, "HIST")
base(foil, re) = Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_FOIL" => foil, "PB_MESH" => "384,128,7e-6,1.18,80,96", "PB_MESH_LE_DS" => "0.0002", "PB_MESH_TE_BASE" => "0", "PB_MESH_REMAP" => "common", "PB_MESH_REMAP_LAW" => "128,1.12,5",
    "PB_MARCH" => "steady", "PB_TURBULENCE" => "sst", "PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "10", "PB_RE" => re, "PB_STEADY_TOL" => "1e-6", "PB_TURB_STEADY_TOL" => "1e-7", "PB_VORTEX" => "point",
    "PB_CPL_VISC_NONORTH" => "jacobian", "PB_TURB_OMEGA_BOUND" => "0.2", "PB_TURB_STEP_RELAX" => "0.5", "PB_CPL_AU" => "mesh", "PB_CPL_RESTART" => "60", "PB_CPL_MAXIT" => "300", "PB_DT" => "0.25", "PB_SST_LAMINAR" => TRIP)
function setup(foil, re, drop, sep, alpha)
    k, src = P.read_knobs(merge(base(foil, re), Dict("PB_ALPHA" => string(alpha)), sep == "none" ? Dict{String,String}() : Dict("PB_SST_SEPARATION" => sep))); b = P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="m"); q = P.remap_spec(k); q === nothing || (b = P.remap_columns(b, q).blocks)
    b = P.freeair_blocks(b); for _ in 1:drop; b = P.coarsen_blocks(b)[1]; end
    fs = P.FreeStream(; alpha); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); st = P.allocate_state(m)
    G = P.lifting_circulation(m, bc, cfg, fs; work=w); P.vortex_projection_start!(st, m, bc, cfg, fs, G; work=w)
    (; k, b, fs, m, bc, cfg, w, st, pv=P.PointVortex(; relax=0.5, every=10, G))
end
function census(c)
    hasproperty(c.w.turb, :a1) || return (; on=0, band=0, act=0, wake=0, lamon=0)
    P.turb_update!(c.w, c.m, c.st, c.bc, c.cfg); T = c.w.turb; w = c.w; m = c.m; n = m.nc; r = zeros(n); on = falses(n); G = -5e-4; blk = Array(m.cblk)
    for i in 1:n
        S = sqrt(2*(w.gux[i]^2 + w.gvy[i]^2) + (w.guy[i] + w.gvx[i])^2); r[i] = S*T.F2[i]/T.w[i]
        T.wnx === nothing && continue
        l, cr = P.sst_separation_sensor(T.wdist[i], T.nu, P.lev(c.st.ux, 1)[i], P.lev(c.st.uy, 1)[i], w.gux[i], w.guy[i], w.gvx[i], w.gvy[i], T.wnx[i], T.wny[i], G); on[i] = l < cr
    end
    lam = T.lam === nothing ? ones(n) : T.lam; mt = P.lev(c.st.mut, 1)./(T.nu); vis = mt .> 1
    band = count(on .& vis .& (r .> 0.275) .& (r .< 0.31)); act = count(on .& vis .& (r .>= 0.31)); wake = count(on .& vis .& [m.xc[i] > 1.0 for i in 1:n])
    (; on=count(on .& vis), band, act, wake, r, onv=on, lamon=count(on .& (lam .== 0)))
end
if abspath(PROGRAM_FILE) == @__FILE__
    foil = ARGS[2] == "naca0012" ? joinpath(SOLVER, "tools", "naca0012_tmr_sharp_app1201.dat") : joinpath(SEC, ARGS[2]*".dat"); re = ARGS[3]; drop = parse(Int, ARGS[4]); cap = parse(Float64, ARGS[5]); chain = ARGS[6] == "chain"; last = nothing
    for sep in split(ARGS[7], ';'), a in ARGS[8:end]
        al = parse(Float64, a); c = setup(foil, re, drop, String(sep), al)
        if chain && last !== nothing
            for f in P.STATE_FIELDS; copyto!(getfield(c.st, f), getfield(last.st, f)); end; c.pv.G = last.pv.G; P.set_farfield!(c.bc, c.m, c.fs, c.pv.G)
        end
        prev = Ref{Any}(nothing); flips = Int[]
        on = (s, r, l) -> (A = hasproperty(c.w.turb, :a1) ? c.w.turb.a1 : nothing; A === nothing || (prev[] === nothing || push!(flips, count(prev[] .!= A)); prev[] = copy(A)))
        r = P.freeair_steady!(c.st, c.m, c.bc, c.cfg, c.fs; wall_cap=cap, vortex=c.pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=c.w, on_step=on)
        q = census(c); h = r.hist; e = h[end]; tl = h[max(1, end-39):end]
        @printf("%-8s %-22s %6.2f deg nc %d %-14s %4d steps %6.1f s CL %.5f CD %.6f | last 40: CL %.5f..%.5f steady %.1e k %.1e w %.1e | on %d (wake %d, laminar %d) of these in band %d, S F2 >= 0.31w %d | flips last 10: %s\n", basename(dirname(SOLVER)), sep, al, c.m.nc, r.outcome, r.nstep, r.wall, r.loads.CL, r.loads.CD,
            minimum(x.CL for x in tl), maximum(x.CL for x in tl), e.steady, e.steady_k, e.steady_w, q.on, q.wake, q.lamon, q.band, q.act, join(flips[max(1, end-9):end], ","))
        s = SHA256_CTX(); for f in P.STATE_FIELDS; update!(s, collect(reinterpret(UInt8, vec(Array(getfield(c.st, f)))))); end; println("   state ", bytes2hex(digest!(s))[1:16]); flush(stdout)
        global last = c
    end
end
