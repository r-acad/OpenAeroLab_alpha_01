# Section screening in the existing Lab process. The optional local catalog is data only.
module SectionDesign
using SHA, JSON3, Printf, HTTP, UUIDs
import ..AirfoilJXBackend, ..AirfoilNurbs, ..AirfoilNurbsExport, ..ControlSurface
const JX=AirfoilJXBackend.JXfoil
const PACK_DIR=joinpath(AirfoilJXBackend.PRIVATE_ROOT,"apps","airfoil_web","engineering")

function load_catalog(dir)
    path=joinpath(dir,"catalog.json")
    isfile(path) || return nothing
    try
        filesize(path)<=16*1024^2 || error("Catalog exceeds 16 MB")
        bytes=read(path)
        key=strip(read(joinpath(dir,"catalog.sha256"),String))
        bytes2hex(sha256(bytes))==key || error("Identity mismatch")
        data=JSON3.read(bytes)
        @assert data.version==1 && length(data.library)==length(data.curves)==length(data.points)
        @assert data.title isa AbstractString && data.aero.pairs isa AbstractVector && data.airCheck.stats isa AbstractVector
        for (i,p) in enumerate(data.library)
            @assert p.id==i==data.points[i].id && bytes2hex(sha256(data.curves[i]))==p.profile.sha
        end
        data
    catch err
        @warn "Ignoring unusable local section catalog" exception=err
        nothing
    end
end
include("evidence.jl")
const PACK=load_catalog(PACK_DIR)
const SECTIONS=PACK===nothing ? () : PACK.library
const LIBSHA=PACK===nothing ? "" : PACK.librarySHA
const KEYS=("naca","dat",("p$(s.id)" for s in SECTIONS)...)
const KNOT=1852/3600
const G=9.80665
const EXAMPLE=(section="naca",variation=2.,chord=450.,span=2.,loading=1.,heave=.3,
               rho=1025.,nu=1.05,air=101.325,vapour=2.34,trip=.01,band=.01,anglechange=.5,flap=0.,naca="2412",dat="",
               cases=[(speed=36.,load=22.,depth=1.2,flap=0.)])
const MOST_CASES=12
const MOST_LIFT=2.5                        # lift coefficient: past this no section without slots has a solution to look for
require(x,s)=x || throw(ArgumentError(s))
number(x)=x isa Real && !(x isa Bool) && isfinite(x)
# The sailing conditions. Each has its own speed, load on the whole foil, depth and flap angle.
function sailing(obj)
    list=get(obj,:cases,nothing)
    require(list isa AbstractVector && 1<=length(list)<=MOST_CASES,"Enter 1 to $MOST_CASES sailing conditions.")
    map(enumerate(list)) do (n,c)
        require(c isa Union{AbstractDict,NamedTuple},"Condition $n is incomplete.")
        function value(k,a,b)
            v=get(c,k,nothing)
            require(number(v) && a<=v<=b,"Condition $n: enter $k from $a to $b.")
            Float64(v)
        end
        (speed=value(:speed,.1,150),load=value(:load,.001,50000),depth=value(:depth,0,100),flap=value(:flap,-12,12))
    end
end
function settings(obj)
    function value(k,a,b)
        x=get(obj,k,nothing)
        require(number(x) && a<=x<=b,"Enter $k from $a to $b.")
        Float64(x)
    end
    section=get(obj,:section,nothing)
    require(section isa AbstractString && section in KEYS,"Select a section.")
    x=(;section=String(section),cases=sailing(obj),variation=value(:variation,0,50),
        chord=value(:chord,1,20000),span=value(:span,.01,200),loading=value(:loading,.5,3),
        heave=value(:heave,0,100),rho=value(:rho,900,1200),nu=value(:nu,.2,5),
        air=value(:air,50,150),vapour=value(:vapour,.1,49),trip=value(:trip,.001,1),
        band=value(:band,0,2),flap=value(:flap,-12,12),anglechange=value(:anglechange,0,5))
    for (n,c) in enumerate(x.cases)
        require(c.speed>x.variation,"Condition $n: the speed must exceed the speed variation.")
        require(c.depth>=x.heave,"Condition $n: the depth variation would lift the foil out of the water.")
        require(section in ("dat","naca") || c.flap==0 && x.flap==0,"The archive outlines already include flap deflection.")
    end
    x
end
function geometry(x,obj)
    if x.section=="dat"
        raw=get(obj,:dat,nothing)
        require(raw isa AbstractString && 0<sizeof(raw)<=240000,"Load a .dat contour of up to 240 kB.")
        t=AirfoilJXBackend.import_dat(String(raw),"section.dat")
        f=AirfoilJXBackend.resolve_airfoil(t["airfoil"];offline=true).airfoil
        name="Imported DAT"
    elseif x.section=="naca"
        code=get(obj,:naca,nothing)
        require(code isa AbstractString && occursin(r"^[0-9]{4}$",code),"Enter four NACA digits.")
        require((code[1]=='0')==(code[2]=='0') && parse(Int,code[3:4])>0,"Invalid NACA camber or thickness.")
        f=JX.naca4_airfoil(parse(Int,code))
        name="NACA "*code
    else
        ref=SECTIONS[parse(Int,x.section[2:end])]
        name="$(PACK.title) P$(ref.id)"
        f=JX.Airfoil(name,collect(Float64,ref.profile.x),collect(Float64,ref.profile.y))
    end
    AirfoilJXBackend._validate_dat_contour(f.x,f.y)
    require(all(isfinite,f.x) && all(isfinite,f.y),"Invalid section coordinates.")
    (;f,name)
end
# One sailing condition at one speed. The load on the whole foil is spread over its span; `loading` is the lift per metre
# at this section over that mean (1.27 in the middle of an elliptic distribution).
function loads_at(x,case,kn)
    v=kn*KNOT
    c=x.chord/1000
    q=.5*x.rho*v^2
    p=1000*(x.air-x.vapour)+x.rho*G*case.depth
    lift=case.load/x.span*x.loading
    re=v*c/(x.nu*1e-6)
    target=1000*lift/(q*c)
    (;kn,v,c,q,lift,target,re,sigma=p/q,shallow=(p-x.rho*G*x.heave)/q,deep=(p+x.rho*G*x.heave)/q)
end
function surface(s)
    require(!isempty(s.ue) && length(s.ue)==length(s.xc) && all(isfinite,s.ue) && all(isfinite,s.xc),"Incomplete surface solution.")
    cp=1 .- s.ue.^2
    require(all(isfinite,cp),"Invalid pressure field.")
    (;x=s.xc,cp)
end

include("convergence.jl")
include("search.jl")
include("service.jl")
end
