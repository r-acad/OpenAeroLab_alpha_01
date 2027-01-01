# edit_bulk.jl: hbox.jl's bulk kernel with 32-bit places and the neighbours' offsets formed once a cell; the arithmetic on the flow is untouched
f = "code_v13/hbox.jl"; s = read(f, String); crlf = occursin("\r\n", s)
a = findfirst("@kernel function bulk!(", s)[1]; b = findnext("\n# gradients of the speeds and of the density", s, a)[1]
new = raw"""
# the neighbours' offsets: one comparison a side instead of six a direction; 32-bit places (19 N must stay below 2^31: 113 million cells a box)
@inline offs(i::Int32, n::Int32, d::Int32) = (ifelse(i == n, (one(Int32) - n)*d, d), ifelse(i == one(Int32), (n - one(Int32))*d, -d))
@inline from(q, x, y, z) = (@inbounds (CX[q] == 1 ? x[2] : CX[q] == -1 ? x[1] : zero(Int32)) + (CY[q] == 1 ? y[2] : CY[q] == -1 ? y[1] : zero(Int32)) + (CZ[q] == 1 ? z[2] : CZ[q] == -1 ? z[1] : zero(Int32)))
@inline quot(a::Int32, b::Int32) = Core.Intrinsics.sdiv_int(a, b)
@kernel function bulk!(fb, ub, @Const(fa), @Const(ua), @Const(flag), @Const(near), @Const(wut), @Const(so), p::Par{T}, N::Int32) where T
    c64 = @index(Global, Linear)
    c = c64 % Int32; o1 = one(Int32); nx, ny, nz = p.nx, p.ny, p.nz; c0 = c - o1; r = quot(c0, nx); i = c0 - r*nx + o1; l = quot(r, ny); j = r - l*ny + o1; k = l + o1
    @inbounds fl = flag[i, k]
    @inbounds if fl == 0x01 || fl > 0x02
        x = offs(i, nx, o1); y = offs(j, ny, nx); z = offs(k, nz, nx*ny); N2 = N + N; N3 = N2 + N
        f = Base.Cartesian.@ntuple 19 q -> fa[c + from(q, x, y, z) + N*(q - 1)%Int32]
        xp = c + x[1]; xm = c + x[2]; yp = c + y[1]; ym = c + y[2]; zp = c + z[1]; zm = c + z[2]; h = T(0.5)
        g = (h*(ua[xp] - ua[xm]), h*(ua[xp+N] - ua[xm+N]), h*(ua[xp+N2] - ua[xm+N2]), h*(ua[yp] - ua[ym]), h*(ua[yp+N] - ua[ym+N]), h*(ua[yp+N2] - ua[ym+N2]), h*(ua[zp] - ua[zm]), h*(ua[zp+N] - ua[zm+N]), h*(ua[zp+N2] - ua[zm+N2]))
        nr = near[i, k] % Int32; tau = T(3)*(p.nu + so[2, i] + subgrid(p.sgs, g, p.csgs) + near_wall(fl, g, p.hm, nr > zero(Int32) ? wut[nr + p.ns*(j - o1)] : zero(T))) + h
        out, dv, _, ux, uy, uz = collide(f, one(T)/tau, p.sigma, pfd_of(g, one(T), tau), (p.Fx, p.Fy, p.Fz)); s = so[1, i]*dv; u = (ux, uy, uz)
        Base.Cartesian.@nexprs 19 q -> fb[c + N*(q - 1)%Int32] = out[q] - dfp(q, u, s, T)
        ub[c] = ux; ub[c+N] = uy; ub[c+N2] = uz; ub[c+N3] = dv - s
    end
end"""
s = s[1:prevind(s, a)] * lstrip(new, '\n') * s[b:end]
old = "kb(s.fb, s.ub, s.fa, s.ua, s.flag, s.near, s.wut, s.so, p, N; ndrange=N)"; occursin(old, s) || error("step!"); s = replace(s, old => "kb(s.fb, s.ub, s.fa, s.ua, s.flag, s.near, s.wut, s.so, p, Int32(N); ndrange=N)")
write(f, s); println("written, crlf ", crlf)
