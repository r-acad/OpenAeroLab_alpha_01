# Coupling between levels (DESIGN.md sections 5 and 6.3) and the recursive step.
#
# Buffers: after `step_level!` + `swap_buffers!`, a level's `f` holds the post-collision state at its new time
# and `g` the one at its previous time; both stay until its next step. The coarse level steps first, then its
# child twice: the child's ghosts are filled from the coarse state at the coarse old time (weight 0) and at the
# half time (weight 1/2, a blend of old and new); after the two sub-steps the fine state is restricted into the
# coarse level's restricted slots at the new time. Transfers go through moments: rho, u and the second-order
# non-equilibrium moments, rescaled by tau_f / (2 tau_c) (coarse to fine) or its inverse, and the populations
# are rebuilt as post-collision-equivalent states at the receiving level's omega.

"rho, u and Pi_neq of slot (k, o) from a population buffer."
@inline function slot_moments(f::Array{T,3}, k::Int, o::Int) where T
    fs = ntuple(i -> (@inbounds f[k, i, o]), Val(Q))
    rho, ux, uy, uz = macros_shifted(fs)
    p = pi_neq_shifted(fs, rho, ux, uy, uz)
    rho, ux, uy, uz, p
end

"Rebuild a post-collision-equivalent shifted population tuple from moments at relaxation rate omega."
@inline function rebuild(rho::T, ux::T, uy::T, uz::T, p::NTuple{6,T}, omega::T) where T
    usq = ux * ux + uy * uy + uz * uz
    keep = one(T) - omega
    ntuple(i -> (@inbounds feq_shifted(i, rho, ux, uy, uz, usq) + keep * fneq_regularised(i, p, ux, uy, uz)), Val(Q))
end

"""
Fill the ghost slots of level `l` from level `l - 1`: donor moments blended between the coarse old (`g`) and new
(`f`) buffers with `weight` (0 = old time, 1/2 = half time), interpolated with the stored donor weights, the
non-equilibrium moments rescaled to the fine level, the populations rebuilt at the fine omega. Writes the fine
level's read buffers (f, u, rho).
"""
# Factor turning the non-equilibrium moments of a post-collision state into those of its pre-collision state,
# 1 / (1 - omega); near omega = 1 the post-collision non-equilibrium carries no information and the transfer
# drops it (the stress across the interface is then slightly off; tau about 1 is outside the LES range of use).
@inline pre_collision_factor(omega::T) where T = abs(one(T) - omega) > T(0.05) ? one(T) / (one(T) - omega) : zero(T)

function fill_ghosts!(st::State{T}, l::Int; weight::T=zero(T)) where T
    Lf = st.mesh.levels[l]; Lc = st.mesh.levels[l - 1]; Sf = st.levels[l]; Sc = st.levels[l - 1]
    isempty(Lf.ghost_slot) && return st
    fnew = Sc.f; fold = Sc.g; ckind = Lc.kind
    # molecular relaxation times of both levels (lattice units of each): tau_f - 1/2 = 2 (tau_c - 1/2)
    tau_c = one(T) / Sc.omega; tau_f = one(T) / Sf.omega
    scale = tau_f / (T(2) * tau_c) * pre_collision_factor(Sc.omega)
    omega_f = Sf.omega
    w1 = weight; w0 = one(T) - weight
    nt = Threads.nthreads(); ranges = chunk_ranges(length(Lf.ghost_slot), nt)
    @threads :static for t in 1:nt
        @inbounds for gi in ranges[t]
            s = Int(Lf.ghost_slot[gi]); k = slot_k(s); o = slot_oct(s)
            rho = zero(T); ux = zero(T); uy = zero(T); uz = zero(T)
            p = (zero(T), zero(T), zero(T), zero(T), zero(T), zero(T))
            for n in 1:8
                d = Int(Lf.ghost_donor[n, gi]); d == 0 && continue
                wn = T(Lf.ghost_w[n, gi]); dk = slot_k(d); dob = slot_oct(d)
                if w1 == zero(T)
                    # the coarse old time: every donor from the old buffer
                    r0, u0, v0, z0, p0 = slot_moments(fold, dk, dob)
                    rho += wn * r0; ux += wn * u0; uy += wn * v0; uz += wn * z0
                    p = ntuple(m -> p[m] + wn * p0[m], Val(6))
                elseif ckind[dk, dob] == K_COVERED
                    # a covered donor holds the fine average restricted at this very time: no blend
                    r1, u1, v1, z1, p1 = slot_moments(fnew, dk, dob)
                    rho += wn * r1; ux += wn * u1; uy += wn * v1; uz += wn * z1
                    p = ntuple(m -> p[m] + wn * p1[m], Val(6))
                else
                    r1, u1, v1, z1, p1 = slot_moments(fnew, dk, dob)
                    r0, u0, v0, z0, p0 = slot_moments(fold, dk, dob)
                    rho += wn * (w0 * r0 + w1 * r1); ux += wn * (w0 * u0 + w1 * u1); uy += wn * (w0 * v0 + w1 * v1); uz += wn * (w0 * z0 + w1 * z1)
                    p = ntuple(m -> p[m] + wn * (w0 * p0[m] + w1 * p1[m]), Val(6))
                end
            end
            pf = ntuple(m -> scale * p[m], Val(6))
            fs = rebuild(rho, ux, uy, uz, pf, omega_f)
            for i in 1:Q; Sf.f[k, i, o] = fs[i]; end
            Sf.u[k, 1, o] = ux; Sf.u[k, 2, o] = uy; Sf.u[k, 3, o] = uz; Sf.rho[k, o] = rho
        end
    end
    st
end

"""
Restrict level `l + 1` into the restricted slots of level `l`: moments averaged over the fluid children (from the
fine level's current `f`), the non-equilibrium moments rescaled by 2 tau_c / tau_f, the populations rebuilt at
the coarse omega. Writes the coarse level's `f`, `u`, `rho` (its current time).
"""
function restrict!(st::State{T}, l::Int) where T
    Lc = st.mesh.levels[l]; Sc = st.levels[l]; Sf = st.levels[l + 1]
    isempty(Lc.restrict_slot) && return st
    tau_c = one(T) / Sc.omega; tau_f = one(T) / Sf.omega
    scale = T(2) * tau_c / tau_f * pre_collision_factor(Sf.omega)
    omega_c = Sc.omega
    nt = Threads.nthreads(); ranges = chunk_ranges(length(Lc.restrict_slot), nt)
    @threads :static for t in 1:nt
        @inbounds for ri in ranges[t]
            s = Int(Lc.restrict_slot[ri]); k = slot_k(s); o = slot_oct(s)
            rho = zero(T); ux = zero(T); uy = zero(T); uz = zero(T); cnt = 0
            p = (zero(T), zero(T), zero(T), zero(T), zero(T), zero(T))
            for n in 1:8
                c = Int(Lc.restrict_child[n, ri]); c == 0 && continue
                r1, u1, v1, z1, p1 = slot_moments(Sf.f, slot_k(c), slot_oct(c))
                rho += r1; ux += u1; uy += v1; uz += z1; p = ntuple(m -> p[m] + p1[m], Val(6)); cnt += 1
            end
            cnt == 0 && continue
            inv = one(T) / T(cnt)
            rho *= inv; ux *= inv; uy *= inv; uz *= inv
            pc = ntuple(m -> scale * inv * p[m], Val(6))
            fs = rebuild(rho, ux, uy, uz, pc, omega_c)
            for i in 1:Q; Sc.f[k, i, o] = fs[i]; end
            Sc.u[k, 1, o] = ux; Sc.u[k, 2, o] = uy; Sc.u[k, 3, o] = uz; Sc.rho[k, o] = rho
        end
    end
    st
end

"""
One step of level `l` and, recursively, two of each finer level; the fine state is restricted afterwards.
`collect` accumulates the momentum exchange of every level in coarse-lattice units (a factor 8^(1-l) per level).
"""
function step_recursive!(st::State{T}, l::Int; collect::Bool=false) where T
    L = nlevels(st.mesh)
    step_level!(st, l; collect=collect, scale=8.0^(1 - l))
    swap_buffers!(st.levels[l])
    if l < L
        fill_ghosts!(st, l + 1; weight=zero(T))
        step_recursive!(st, l + 1; collect=collect)
        restrict!(st, l)                                # the half-time fine average into the covered donors
        fill_ghosts!(st, l + 1; weight=T(0.5))
        step_recursive!(st, l + 1; collect=collect)
        restrict!(st, l)                                # the new time
    end
    st
end

"Initial consistency after `initialise!`: restrict every level into its parent and fill every level's ghosts."
function couple_initial!(st::State{T}) where T
    L = nlevels(st.mesh)
    for l in L-1:-1:1
        restrict!(st, l)
        # the restriction wrote the coarse `f`; mirror it into `g` so that a time blend at step 1 is consistent
        copyto!(st.levels[l].g, st.levels[l].f); copyto!(st.levels[l].v, st.levels[l].u); copyto!(st.levels[l].rhob, st.levels[l].rho)
    end
    for l in 2:L
        fill_ghosts!(st, l; weight=zero(T))
        copyto!(st.levels[l].g, st.levels[l].f); copyto!(st.levels[l].v, st.levels[l].u); copyto!(st.levels[l].rhob, st.levels[l].rho)
    end
    st
end
