include("common.jl")
const ARGS2 = ARGS[2]
for id in ARGS[1:1], h in parse.(Float64, split(ARGS[3], ",")), side in ("lower", "symmetric"), rf in ("standard", "fine"), res in (ARGS2,)
    s = try
        c = case(id; flap=h, side, refine=rf, resolution=res); b = redirect_stdout(() -> PBCav.refine_blocks(gen(c), c.k, c.call), devnull); r = checks(b, c.k); p = r.plan.refine
        string(p.admitted ? "ADMITTED q $(round(p.q_used, digits=2)) " : "refused ", isempty(r.f) ? "run checks PASS" : "run checks FAIL " * join(r.f, "; "))
    catch e; "ERROR " * short(e) end
    println("$id h $h $side tip $rf mesh $res: $s"); flush(stdout)
end
