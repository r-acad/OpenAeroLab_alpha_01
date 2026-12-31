s0 = read(joinpath(@__DIR__, "march.jl"), String); include_string(Main, s0[1:first(findfirst("# A: both", s0))-1], "march")
o = P.SteadyOptions(tr_way=40)
for a in (1e-3, 1e-4, 3e-5)
    seen = Float64[]
    run("no standstill, spoiled by 1 +- $a", u + 0.03, l; opt=o, hook=(y, st, r, x) -> (y.up.s != y.up.from && isnan(y.up.wall) && (isempty(seen) && push!(seen, r.step); push!(seen, r.CD); x[:n] += 1; spoil!(st, 1 + a*(-1)^r.step))))
    println("  steps spoiled ", length(seen) - 1, ", drag during them ", extrema(seen[2:end]), ", last ", seen[end], " residual counted from step ", seen[1])
end
