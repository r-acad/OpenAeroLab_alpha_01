# The time march of two solver trees on one knob table: loads and the restart file's state.   julia --project=<solver>/src/pbcav identity.jl <solver> <case.toml dir> <outdir> <PB_KNOB=value>...
using TOML
const SV,CD,OUTD=ARGS[1:3];c=TOML.parsefile(joinpath(CD,"case.toml"));mkpath(OUTD)
for (k,v) in c["knobs"];ENV[k]=v;end
merge!(ENV,Dict("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>joinpath(CD,c["foil"]),"PB_RE"=>string(c["reynolds"]),"PB_OUT_DIR"=>OUTD))
for a in ARGS[4:end];k,v=split(a,'=';limit=2);ENV[k]=v;end
empty!(ARGS);include(joinpath(SV,"tools","pbcav_driver.jl"))
