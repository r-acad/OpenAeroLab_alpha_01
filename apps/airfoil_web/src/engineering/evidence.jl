# Local measurements are optional. A corrupt or incomplete pack must not stop design work.
function load_evidence(dir)
    path=joinpath(dir,"evidence.json")
    isfile(path) || return nothing
    try
        filesize(path)<=8*1024^2 || error("Evidence exceeds 8 MB")
        bytes=read(path)
        key=strip(read(joinpath(dir,"evidence.sha256"),String))
        bytes2hex(sha256(bytes))==key || error("Evidence identity mismatch")
        e=JSON3.read(bytes)
        @assert e.version==1 && length(e.archive.b)==4 && length(e.archive.y)==7
        @assert length(e.panels)==3 && length(e.archive.water)==2 && length(e.refine)==length(e.beta)==6
        @assert length(e.gas.rows)==6 && length(e.sa.rows)==3 && length(e.panelRows)==45 && length(e.archive.gas)==2 && e.fresh.a==10
        @assert length(e.geometry)==length(e.imported)==64 && e.fresh.pressure.rows isa AbstractVector
        @assert e.sharp isa AbstractString && bytes2hex(sha256(e.sharp))==e.geometry
        e
    catch err
        err isa InterruptException && rethrow()
        @warn "Local solver comparisons unavailable" exception=err
        nothing
    end
end
const EVIDENCE=load_evidence(PACK_DIR)
