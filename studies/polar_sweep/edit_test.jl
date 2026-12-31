f = joinpath(ARGS[1],"tools","tests","lowspeed_sweep.jl"); s = read(f, String); i = findfirst("@testset \"the solver: the same digits", s); @assert i !== nothing
write(f, s[1:first(i)-1] * """
@testset "the solver: the same digits as with a process per angle, the same loads from the trend" begin
    sharp = joinpath(ROOT, "solvers", "pbcav_s1030", "tools", "naca0012_tmr_sharp_app1201.dat"); xs = [0.5*(1 - cospi(i/200)) for i in 0:200]
    y(x) = 0.6*(0.2969*sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4) + 0.005x; blunt = joinpath(SCRATCH, "blunt.dat")        # NACA 0012 opened to a 1 % base
    open(io -> (println(io, "opened NACA 0012"); foreach(x -> println(io, x, " ", y(x)), reverse(xs)); foreach(x -> println(io, x, " ", -y(x)), xs[2:end])), blunt, "w")
    alphas = [0.0, 2.0, 4.0]
    case(foil, topology) = Dict("airfoil" => Dict("path" => foil), "sweep" => Dict("enabled" => true, "start" => 0.0, "stop" => 4.0, "step" => 2.0),
        "flow" => Dict{String,Any}("reynolds" => 3e6, "lowspeed_resolution" => "smoke", "lowspeed_topology" => topology))
    angles(name, c, sweep) = [B._lowspeed_point(c, c["airfoil"]["path"], c["flow"], a, mkpath(joinpath(SCRATCH, name, string(a))), identity, identity; sweep) for a in alphas]
    function whole(name, c)                                                              # as the app runs it
        logs = String[]; r = B.run_case(c, "lowspeed", joinpath(SCRATCH, name); log=l -> push!(logs, l)); @test r["status"] == "completed"
        r["points"]
    end
    c = case(sharp, "sharp"); h = case(blunt, "ch_native"); s = B._lowspeed_sweep("lowspeed", alphas)
    jobs = [@async(try angles("one", c, s) finally B.close_sweep!(s) end), @async(angles("each", c, nothing)), @async(whole("trend", c)), @async(whole("trend_ch", h)), @async(angles("each_ch", h, nothing))]
    one, each, trend, trend_ch, each_ch = fetch.(jobs)
    raw(p) = B.TOML.parsefile(p["artifacts"]["result_toml"])
    for i in eachindex(alphas)
        @test all(k -> one[i][k] === each[i][k], ("cl", "cd", "cm")) && raw(one[i])["steps"] == raw(each[i])["steps"]
        for (t, e) in ((trend, each), (trend_ch, each_ch))
            @test t[i]["status"] == e[i]["status"] == "completed" && isapprox(t[i]["cl"], e[i]["cl"]; atol=2e-6) && isapprox(t[i]["cd"], e[i]["cd"]; atol=2e-7)
            @test raw(t[i])["trend_from"] == (i == 3 ? [0.0, 2.0] : []) && raw(t[i])["coarse_start_used"] == raw(e[i])["coarse_start_used"] == false        # (the smoke mesh is too small to coarsen)
            println(@sprintf("%4.1f deg: fresh %d steps, sweep %d steps, dCL %.1e, dCD %.1e", alphas[i], raw(e[i])["steps"], raw(t[i])["steps"], t[i]["cl"] - e[i]["cl"], t[i]["cd"] - e[i]["cd"]))
        end
    end
    @test trend[2]["continuation"] == trend_ch[2]["continuation"] == "Starts from the trend of the last two angles" && trend[1]["continuation"] == "Fresh start"
    @test any(n -> occursin("trend of the angles 0 and 2 degrees", n), trend[3]["notes"]) && any(n -> occursin("trend of the angles 0 and 2 degrees", n), trend_ch[3]["notes"])
end
""")
