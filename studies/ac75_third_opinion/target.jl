# target.jl <point> [set]: the incidence in the section file's frame that gives the target lift, from the two nearest settled runs of read.jl's table (set trip, fine or nose; fine and nose fall back on trip)
using Printf
const ROT=(0.454651,-0.581130,-0.625101,-0.144834,-0.753130,-1.004475); k=ARGS[1]; want=length(ARGS)>1 ? ARGS[2] : "trip"
rows=[match(r"^p(\d) (\S+)\s+STEADY\s+incidence\s+(\S+) lift (\S+) \(target (\S+)\)",l) for l in eachline(`$(Base.julia_cmd()) --startup-file=no read.jl`)]
pick(s)=[(parse(Float64,m[3]),parse(Float64,m[4]),parse(Float64,m[5])) for m in rows if m!==nothing && m[1]==k && m[2]==s]
v=pick(want); t=sort(pick("trip");by=q->abs(q[2]-q[3])); slope=(t[2][2]-t[1][2])/(t[2][1]-t[1][1]); a=isempty(v) ? t[1] : argmin(q->abs(q[2]-q[3]),v)
if length(v)>=2; s=sort(v;by=q->abs(q[2]-q[3])); global slope=(s[2][2]-s[1][2])/(s[2][1]-s[1][1]); end
@printf("%.6f\n",a[1]+(a[3]-a[2])/slope+ROT[parse(Int,k)])
