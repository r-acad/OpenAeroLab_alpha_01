include("files.jl")
include("metric.jl")
using Test,JSON3
@testset "HL1 reader on synthetic data" begin
    rows=[(0.,0.,.01),(2.,.2,.02),(4.,.4,.03),(6.,.2,.1)]
    @test bracket(rows,1.,1,2)==.1
    @test bracket(rows,2.,1,2)==.2
    @test isnothing(bracket(rows,-.1,1,2))
    @test isnothing(bracket(rows,6.1,1,2))
    @test isnothing(bracket(rows,.3,2,3))
    @test isnothing(bracket([(0.,1.,.1),(1.,1.,.2)],1.,2,3))
    @test compareforce(rows,2.,.3,.025).matchcd≈.025
    @test compareforce(rows,2.,.2,.02).decision=="screen"
    @test compareforce(rows,2.,.2,.03).decision=="review"
    @test compareforce(rows,2.,.5,.03).decision=="unresolved"
    @test compareforce(rows,2.,.4,.03).matched==0.
    @test verdict(.05,10.,-10.)=="screen"
    @test verdict(.050001,0.,0.)=="review"
    @test verdict(.0,0.,-10.01)=="review"
    @test verdict(0.,nothing,0.)=="unresolved"
    case(d)=(;cd=d,cl=.2,cdp=nothing,cdf=nothing,scores=Dict(80=>compareforce(rows,2.,.2,d)))
    @test difference(case(.02),case(.0201),80).flag==false
    @test difference(case(.02),case(.021),80).flag==true
    @test difference(case(.02),case(.021),80).at_lift_pp≈5.
    @test difference(case(.0219),case(.0221),80).flag==true
    @test difference(case(.021),case(.02),80).change<0
    @test JSON3.read(JSON3.write(case(.02)),Dict{String,Any})["scores"]["80"] isa AbstractDict
    t=JSON3.read("""{"point":{"native_geometry":{"x":[0.0,1.0]}}}""",Dict{String,Any})
    @test t["point"]["native_geometry"]["x"]==[0.,1.]
    t["point"]["add"]=1
    @test t["point"]["add"]==1
    @test only(findall(==("lab"),grids))==1
    bad(ex)=ex isa Expr && (ex.head in (:error,:incomplete) || any(bad,ex.args))
    @test !bad(Meta.parseall(read(here("reader.jl"),String)))
end
