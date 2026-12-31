using JSON3
s=JSON3.read(read(joinpath(@__DIR__,"gas.json")))
println(s.winner)
for r in s.rows
    p=r.pressure
    println((r.arm,r.level,r.qualified,r.cl,r.cd,r.flags,p.all.count,p.all.total,p.all.mae,p.all.worst,p.peak.error,p.shock.computed.x,p.shock.measured.x,p.shock.error))
end
