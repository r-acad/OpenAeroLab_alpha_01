# t5.jl : rule T5 and the strict reading of T2 from results/reading.txt; writes results/family.csv and results/band.csv for the public page
using Printf
L = readlines(joinpath(@__DIR__, "results", "reading.txt")); num(s) = parse(Float64, s)
M = [match(r"^mesh 1/\d, +(\d+) cells.*lift ([\d.]+) .*drag ([\d.]+) .*pressure ([\d.]+) \+ friction ([\d.]+), moment ([-\d.]+), shock ([\d.]+)", l) for l in L]; M = filter(!isnothing, M)
open(joinpath(@__DIR__, "results", "family.csv"), "w") do io
    println(io, "cells,cl,cd,cd_pressure,cd_friction,cm,shock"); for m in M; println(io, join(m.captures, ',')); end
end
i = findfirst(==("on the middle mesh"), L); names = ("lift", "drag", "moment", "shock"); B = Dict(n => num.([m.match for m in eachmatch(r"[-+]?\d+\.\d+", replace(l, "0.1 degree" => "", "Mach 0.730" => ""))]) for (n, l) in zip(names, L[i+1:i+4]))
open(joinpath(@__DIR__, "results", "band.csv"), "w") do io
    println(io, "run,cl,cd,cm,shock"); row(s, k) = println(io, s, ',', join([@sprintf("%.6f", B[n][1] + (k == 0 ? 0 : B[n][k])) for n in names], ','))
    row("as on the page", 0); row("Spalart-Allmaras model", 2); row("Mach 0.730", 4)
end
c = Dict("lift" => 2, "drag" => 3, "moment" => 6, "shock" => 7); v(n) = [num(m.captures[c[n]]) for m in M]
tunnel = ["lift" => (0.7861, "corrected for the walls"), "lift" => (0.803, "as printed"), "drag" => (0.0168, "wake"), "moment" => (-0.0948, "corrected"), "moment" => (-0.099, "as printed"), "shock" => (0.5972, "taps")]
Ufine = Dict("lift" => NaN, "drag" => 5.71e-5, "moment" => 3.65e-5, "shock" => 1.66e-4); acc = Dict("lift" => 0.003, "drag" => 0.0, "moment" => 0.0, "shock" => 0.0125)
for (n, (t, how)) in tunnel
    x = v(n); three = 3*maximum(abs(a - b) for a in x for b in x); u = isnan(Ufine[n]) ? three : Ufine[n]; f = n == "lift" ? x[3]*cosd(2.79) + v("drag")[3]*sind(2.79) : x[3]; d = f - t; s = sqrt(u^2 + B[n][5]^2 + acc[n]^2)
    @printf("%-6s %-24s fine mesh %+.6f measured %+.5f difference %+.5f (%+.1f %%); mesh %.5f (three-times rule %.5f = %.2f %%), input %.5f, measurement %.5f, together %.5f; other model %+.5f: %s\n", n, how, f, t, d, 100d/abs(t), u, three, 100three/abs(x[3]), B[n][5], acc[n], s, B[n][2], abs(d) < s ? "inside" : "OUTSIDE")
end
