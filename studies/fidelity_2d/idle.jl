using HTTP
include(joinpath(@__DIR__,"../../../01_PUBLIC_PROJECT_REPOSITORY/apps/airfoil_web/src/protocol.jl"))
const url="http://127.0.0.1:8058"
recent=AirfoilWire.decode(HTTP.get(url*"/api/recent").body,:msgpack)
println("Recent records ",length(recent["items"]))
for q in recent["items"]
    if get(q,"live",false)==true
        println("Live record ",q["status"])
    end
    @assert !(q["status"] in ("running","cancelling","queued"))
end
println("No active recent jobs")
