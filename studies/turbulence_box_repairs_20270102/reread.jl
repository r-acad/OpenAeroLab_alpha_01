# reread.jl : lengths of the separated zone of the patched hump runs, from the coarse box alone (as before 2 January) and from the finest cells at each place
const P = normpath(joinpath(@__DIR__, "..", "..")); cd(joinpath(P, "validation", "lbm_hump_20261229")); push!(empty!(ARGS), "none"); include(joinpath(P, "TEMP_DELETEABLE", "tb1", "studies", "lbm_hump_20261229", "read_hump.jl"))
for n in ("h300p", "h300pw", "h300q", "h300qw", "h300qw40")
    r = load(n); T = r.nb*r.blk; a = T > 30 ? 15. : T > 18 ? 10. : 7.5; q = reading(n, a, T; show=false); old = bubble(q.x, smooth(2 .* means(r, a, T)[2][1:r.nx] ./ r.U^2, max(1, round(Int, .005r.M))))
    @printf("%-9s %4.1f to %4.1f chords: coarse box alone %.3f %.3f length %.3f; finest cells %.3f %.3f length %.3f (%+.1f %%)\n", n, a, T, old..., old[2] - old[1], q.s, q.e, q.L, 100(q.L/.435 - 1)); flush(stdout)
end
