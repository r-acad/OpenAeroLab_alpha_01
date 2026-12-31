# linear_check.jl <solver folder> <run folder> <modes .jls> <angle> : how linear the balances are about the steady flow along its slowest mode: r(q0 + e Re x) against e Re(lambda M x), for falling e (E3 of R8.md)
src = read(joinpath(@__DIR__, "newton_time.jl"), String); ARGS2 = ARGS; length(ARGS) == 4 && push!(ARGS, "none"); i = findfirst("keep!(q) =", src).start; include_string(Main, src[1:i-1])
MD = massdiag(C); SF = S.Store(Float64, C); lin = real.(z.lambda .* MD .* z.x); r0 = S.balances(C, SF, q0, ANG)[1]; L0 = S.balances(C, SF, q0, ANG)[2][1]; e1 = e/num("eps", .01)
# the size of a balance: the steady matrix's largest entry of its row times the unknown's size, as in the march
E = S.linearise(C, S.Store(S.Dual, C), S.Pattern(C), q0, ANG); sc = 1 ./ S.rowmax(E.A*Diagonal(S.sizes(C, q0)))
println("growth ", real(z.lambda), " Strouhal ", imag(z.lambda)/2pi, " remainder of the mode ", z.rem, "; steady balances ", maximum(abs, sc .* r0)); jx = E.A*real.(z.x); println("matrix times mode against lambda M x: largest scaled difference ", maximum(abs, sc .* (jx .- lin))/maximum(abs, sc .* lin))
name = ("u", "v", "p", "k", "omega")
for f in (.01, .002, 2e-4, 2e-5, 2e-6), sg in (1, -1)
    ee = sg*f*e1; q = q0 .+ ee .* real.(z.x); clip = count(q[S.cell(c, s)] < .05q0[S.cell(c, s)] for c in 1:m.nc, s in 4:5); for c in 1:m.nc, s in 4:5; j = S.cell(c, s); q[j] = max(q[j], .05q0[j]); end
    r, l = S.balances(C, SF, q, ANG); d = sc .* ((r .- r0) ./ ee .- jx); ref = maximum(abs, sc .* jx); o = sortperm(abs.(d); rev=true); big = [j for j in o[1:min(2000, end)] if abs(d[j]) > .05ref]
    @printf("e %+.0e: lift slope %.6e; clipped %d; largest departure %.3f of the largest term, entries over 5 %%: %d", ee/e1, (l[1] - L0)/ee, clip, abs(d[o[1]])/ref, length(big))
    cells = unique(S.rowcell(C, j) for j in o[1:6]); println("  at ", [(round(m.xc[c]; digits=3), round(m.yc[c]; digits=3)) for c in cells]); flush(stdout)
end
