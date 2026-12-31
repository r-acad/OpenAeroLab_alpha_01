# Command of the readers:
#   julia read.jl b|lab|dense <registration digest>
#   julia read.jl check    the same Stage C path on HL1's closed runs; before registration; writes nothing
# Flat top-level statements, as in HL1's reader, so that every included definition is visible to the statements after it.
include("read_lib.jl")
const PART=ARGS[1]
PART in ("b","lab","dense","check") || error("reader argument")
PART=="check" || check_registered(ARGS[2])
include(hl1("files.jl"))
include(hl1("metric.jl"))
include(joinpath(LABSRC,"server.jl"))
include(hl1("admit.jl"))
include("read_c.jl")
PART=="b" && read_b()
PART in ("lab","dense") && read_stage_c(PART)
PART=="check" && println("CHECK ",read_c("lab",hl1("lab"),hl1("lab.out"))," ",read_c("dense",hl1("dense"),hl1("dense.out")))
