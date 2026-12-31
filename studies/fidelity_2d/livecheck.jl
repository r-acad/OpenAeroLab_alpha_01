using HTTP, SHA, JSON3, Test
root=realpath(joinpath(@__DIR__,"../../../01_PUBLIC_PROJECT_REPOSITORY"))
url="http://127.0.0.1:"*string(parse(Int,ARGS[1]))
@testset "Installed files and real Workbench" begin
    for s in eachline(joinpath(@__DIR__,"installed.sha256"))
        expected,path=split(s," *";limit=2)
        @test bytes2hex(sha256(read(joinpath(root,path))))==expected
    end
    for path in ("/","/airfoil-lab","/aero-lab","/solvers","/api/health","/static/engineering.html","/static/styles/engineering.css",
                 "/static/scripts/engineering.js","/static/scripts/analysis_review.js","/common-static/workbench.js")
        r=HTTP.get(url*path;status_exception=false)
        @test r.status==200
        println("Served ",path," ",r.status)
        flush(stdout)
    end
    for (path,phrase) in (("/airfoil-lab","water-factor"),("/static/scripts/engineering.js","Recheck in JXfoil"),
            ("/static/scripts/app.js","jxfoil_prescribed"),("/static/scripts/analysis_review.js","station_coverage"))
        @test occursin(phrase,String(HTTP.get(url*path).body))
    end
    function request(op,obj)
        r=HTTP.post(url*"/api/airfoil/design/"*op,["Origin"=>url,"Content-Type"=>"application/json","X-Airfoil-Design"=>"1"],JSON3.write(obj))
        @test r.status==200
        JSON3.read(r.body)
    end
    cat=request("catalog",(;))
    @test length(cat.library)==length(cat.points)==6
    @test length(cat.aero.pairs)==14
    @test length(cat.airCheck.rows)==15
    @test 11<request("preview",cat.preset).tc<13
end
for n in ARGS[2:end]
    rows=collect(eachmatch(r"(?m)^[^\n|]*\|\s+(\d+)\s+(\d+)\s+(?:\d+m)?[\d.]+s",read(joinpath(@__DIR__,n*".out"),String)))
    @assert !isempty(rows) && all(r->r[1]==r[2],rows)
    println(n," checks passed ",sum(parse(Int,r[1]) for r in rows))
end
