# read_cured.jl : read.jl for the package with the derivative step in double precision (branch panel-derivatives)
using Printf; cd(@__DIR__); num(s) = parse(Float64, s); D = Dict(); Q = Dict(); H = Dict()
for w in ("copy", "cured"), t in ("free", "strips"); c = ""; for l in eachline("results/$(w)_$t.txt")
    m = match(r"^CASE NACA (\d+) Re (\S+) (\d+) deg (\w+)", l); m === nothing || (c = "$(m[1]) $(m[3]) deg $(m[4])"; H[(w, c)] = l)
    m = match(r"^  (\w+) +derivative  dC_L (\S+)  dC_m (\S+)", l); m === nothing || (D[(w, c, m[1])] = num.((m[2], m[3])))
    m = match(r"^  (\w+) +step (\S+)  dC_L (\S+) \(.*?\)  dC_m (\S+) \(.*?\).*transition \S+ \S+ (.*)$", l); m === nothing || push!(get!(Q, (c, m[1]), []), (num(m[2]), num(m[3]), num(m[4]), isempty(strip(m[5])))); end; end
close_(a, b; rel = .01) = abs(b) < .02 ? abs(a - b) <= 2e-4 : abs(a - b) <= rel*abs(b); pc(a, b) = 100*(a - b)/abs(b)
for dir in ("thickness", "camber", "incidence"); println("\n", dir); for c in sort(unique(k[1] for k in keys(Q))); d = D[("copy", c, dir)]; e = get(D, ("cured", c, dir), (NaN, NaN))
    for (j, n) in ((1, "C_L"), (2, "C_m")); q = Q[(c, dir)]; flat = [i for i in 1:length(q)-2 if all(x -> x[4], q[i:i+2]) && (v = [x[1+j] for x in q[i:i+2]]; maximum(v) - minimum(v) <= .002*abs(v[2]))]
        mid = isempty(flat) ? NaN : q[flat[argmin([(v = [x[1+j] for x in q[i:i+2]]; maximum(v) - minimum(v)) for i in flat])]+1][1+j]
        @printf("  %-22s %s derivative %+.6f  flat part from step %s: %+.6f (%+.4f %%) D1 %s | delivered %+.6f (%+.3f %%) D2 %s | largest step 1e-2: %+.1f %%\n", c, n, d[j], isempty(flat) ? "-" : @sprintf("%.0e", q[flat[1]][1]), mid, pc(d[j], mid), isempty(flat) ? "NOT DECIDED" : close_(d[j], mid) ? "met" : "MISSED", e[j], pc(e[j], d[j]), close_(e[j], d[j]) ? "met" : "MISSED", pc(q[1][1+j], d[j])); end; end; end
println(); for (k, l) in sort(collect(H)); k[1] == "cured" && println(l[1:min(end, 210)]); end
