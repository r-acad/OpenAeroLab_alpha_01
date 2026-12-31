using JSON3,Printf
function pressure(r)
    p=r.pressure
    isnothing(p) && return
    println("  Cp ",p.all," peak ",p.peak," nose ",p.nose," shock ",p.shock)
end
for mode in ARGS
    s=JSON3.read(read(joinpath(@__DIR__,mode*".json")))
    if mode=="archive"
        println(s.stats)
        for r in s.b
            println(r.a," ",r.qualified," ",r.flags," ",r.forces[1])
            pressure(r)
        end
        for r in s.y
            println(r.a," ",r.qualified," ",r.flags)
        end
        for r in s.water
            println(r.run," ",r.verdict," ",r.flags," ",(r.cl,r.cd,r.length_c,r.spread,r.shift,r.pressure.all))
        end
        for r in s.gas
            println(r.n," ",r.qualified," ",r.flags)
            pressure(r)
        end
    elseif mode=="refine"
        for r in s
            println((r.m,r.divisor,r.reduced,r.steps,r.nr,r.cl,r.cd,r.vapour,r.delta_cl,r.delta_cd,r.delta_vapour))
        end
    elseif mode=="gas"
        println("preferred ",s.winner)
        for r in s.rows
            println((r.arm,r.level,r.qualified,r.cl,r.cd,r.flags))
            pressure(r)
        end
    else
        println(s.qualified," ",s.flags," ",(s.cl,s.cd,s.context,s.residual,s.k,s.w))
        pressure(s)
    end
end
