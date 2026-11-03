# The run state: per level, two population buffers (post-collision at t and at t + 1), two velocity buffers and
# two density buffers, in the mesh's oct layout. DESIGN.md sections 3 and 5. Populations are shifted (f - w_i).
using Base.Threads

mutable struct LevelState{T<:AbstractFloat}
    f::Array{T,3}            # (8, Q, nocts) buffer A
    g::Array{T,3}            # buffer B
    u::Array{T,3}            # (8, 3, nocts) velocity A
    v::Array{T,3}            # velocity B
    rho::Matrix{T}           # (8, nocts) density A
    rhob::Matrix{T}          # density B
    nu::T                    # molecular viscosity, lattice units of this level
    omega::T
    real_octs::Vector{Int32} # the octs the step iterates
    chunks::Vector{UnitRange{Int}}   # thread partition of real_octs
    tau_w::Vector{T}         # wall-model friction velocity per cut cell (phase 4)
end

mutable struct State{T<:AbstractFloat}
    mesh::OctMesh
    cfg::CaseConfig
    scaling::LatticeScaling
    levels::Vector{LevelState{T}}
    step::Int                # coarse steps completed
    u_inlet::T               # current inlet speed, lattice units (the same on every level)
    u_target::T
    inlet_dir::NTuple{3,T}   # unit vector of the inlet velocity (alpha/beta are applied to the geometry, so +x)
    forces::Vector{Float64}  # last total force (lattice units of the finest level, converted at output): Fx, Fy, Fz
    tri_force::Matrix{Float64}      # (3, ntriangles) per-triangle force, last collection
    thread_tri::Vector{Matrix{Float64}}  # per-thread accumulators
    mass0::Float64
end

function chunk_ranges_min(n::Int, nt::Int, minsize::Int)
    nt = max(1, min(nt, cld(n, minsize)))
    chunk_ranges(n, nt)
end

"Allocate the state at rest (rho = 1, u = 0: shifted populations are zero) with first touch by the owning thread."
function State(mesh::OctMesh, cfg::CaseConfig, ::Type{T}) where {T<:AbstractFloat}
    sc = lattice_scaling(cfg)
    nt = nthreads()
    levels = LevelState{T}[]
    for (l, Lv) in enumerate(mesh.levels)
        real_octs = Int32[o for o in 1:Lv.nocts if Lv.real[o]]
        chunks = chunk_ranges_min(length(real_octs), nt, 64)
        f = Array{T,3}(undef, 8, Q, Lv.nocts); g = similar(f)
        u = Array{T,3}(undef, 8, 3, Lv.nocts); v = similar(u)
        rho = Matrix{T}(undef, 8, Lv.nocts); rhob = similar(rho)
        # first touch: real octs by their thread, the rest (ghost, boundary) by thread 1
        @threads :static for t in 1:length(chunks)
            @inbounds for oi in chunks[t]
                o = real_octs[oi]
                for i in 1:Q, k in 1:8; f[k, i, o] = zero(T); g[k, i, o] = zero(T); end
                for a in 1:3, k in 1:8; u[k, a, o] = zero(T); v[k, a, o] = zero(T); end
                for k in 1:8; rho[k, o] = one(T); rhob[k, o] = one(T); end
            end
        end
        for o in 1:Lv.nocts
            Lv.real[o] && continue
            @inbounds for i in 1:Q, k in 1:8; f[k, i, o] = zero(T); g[k, i, o] = zero(T); end
            @inbounds for a in 1:3, k in 1:8; u[k, a, o] = zero(T); v[k, a, o] = zero(T); end
            @inbounds for k in 1:8; rho[k, o] = one(T); rhob[k, o] = one(T); end
        end
        nu = T(sc.nu_lattice[l])
        push!(levels, LevelState{T}(f, g, u, v, rho, rhob, nu, omega_of(nu), real_octs, chunks, zeros(T, length(Lv.cut_slot))))
    end
    ntri = max(length(mesh.triangles), 1)
    State{T}(mesh, cfg, sc, levels, 0, zero(T), T(sc.u_lattice), (one(T), zero(T), zero(T)), zeros(3), zeros(3, ntri), [zeros(3, ntri) for _ in 1:nt], 0.0)
end

"Set a uniform or user-given initial field: `init(p) -> (rho, ux, uy, uz)` in lattice units."
function initialise!(st::State{T}, init) where T
    for (l, Lv) in enumerate(st.mesh.levels)
        S = st.levels[l]
        for o in 1:Lv.nocts, k in 1:8
            kd = Lv.kind[k, o]
            (kd == K_FLUID || kd == K_GHOST || kd == K_COVERED) || continue
            rho, ux, uy, uz = init(slot_centre(Lv, slot_id(k, o)))
            rho = T(rho); ux = T(ux); uy = T(uy); uz = T(uz); usq = ux * ux + uy * uy + uz * uz
            @inbounds for i in 1:Q
                S.f[k, i, o] = feq_shifted(i, rho, ux, uy, uz, usq); S.g[k, i, o] = S.f[k, i, o]
            end
            @inbounds S.u[k, 1, o] = ux; S.u[k, 2, o] = uy; S.u[k, 3, o] = uz
            @inbounds S.v[k, 1, o] = ux; S.v[k, 2, o] = uy; S.v[k, 3, o] = uz
            @inbounds S.rho[k, o] = rho; S.rhob[k, o] = rho
        end
    end
    nlevels(st.mesh) > 1 && couple_initial!(st)
    st.mass0 = total_mass(st)
    st
end

"Total mass over the fluid leaves of all levels, weighted by cell volume (finest-cell units), in Float64."
function total_mass(st::State)
    m = 0.0; L = nlevels(st.mesh)
    for (l, Lv) in enumerate(st.mesh.levels)
        S = st.levels[l]; w = 8.0^(L - l)
        for o in S.real_octs, k in 1:8
            Lv.kind[k, o] == K_FLUID && (m += w * Float64(S.rho[k, o]))
        end
    end
    m
end

"Total momentum (finest-cell units) over the fluid leaves."
function total_momentum(st::State)
    p = zeros(3); L = nlevels(st.mesh)
    for (l, Lv) in enumerate(st.mesh.levels)
        S = st.levels[l]; w = 8.0^(L - l)
        for o in S.real_octs, k in 1:8
            Lv.kind[k, o] == K_FLUID || continue
            r = Float64(S.rho[k, o])
            for a in 1:3; p[a] += w * r * Float64(S.u[k, a, o]); end
        end
    end
    p
end
