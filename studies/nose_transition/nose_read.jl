# The nose runs against the tunnel (Ladson, NASA TM 4074, Re 6e6, three grit sizes): drag at the same angle and at the same lift, in per cent; lift at the same angle.
#   nose_read.jl <repo> <run file>...
using Printf
D=Dict{String,Vector{NTuple{3,Float64}}}();z=""
for l in eachline(joinpath(ARGS[1],"apps","airfoil_web","data","references","naca0012_ladson.dat"))
    m=match(r"t=\"(.*?)\"",l);m===nothing || (global z=m[1];D[z]=[];continue);v=tryparse.(Float64,split(l));z!="" && length(v)>=3 && all(!isnothing,v[1:3]) && push!(D[z],(v[1],v[2],v[3]))
end
"The rows up to the first largest lift, sorted by angle."
rows(g)=(r=sort(D[g];by=first);r[1:argmax([q[2] for q in r])])
function at(r,x,i,o);k=[q[i] for q in r];v=[q[o] for q in r];p=sortperm(k);k=k[p];v=v[p];(k[1]<=x<=k[end]) || return NaN;j=clamp(searchsortedlast(k,x),1,length(k)-1);k[j+1]==k[j] ? v[j] : v[j]+(v[j+1]-v[j])*(x-k[j])/(k[j+1]-k[j]);end
G=sort([g for g in keys(D) if occursin("grit",g)]);println("tunnel series: ",G)
println(rpad("angle  laminar to (upper/lower)",32),"  CL       CD       ",join([rpad(replace(g," grit"=>"")*" grit: lift, drag at angle, at lift",38) for g in G]))
for f in ARGS[2:end],l in eachline(f)
    m=match(r"^alpha\s+(\S+) nose (\S+)\s+(\S+)\s+(\d+) steps\s+(\S+) s\s+CL (\S+) CD (\S+)",l);m===nothing && continue
    a,cl,cd=parse.(Float64,(m[1],m[6],m[7]));print(@sprintf("%5.1f  %-14s %-10s %7.4f %8.5f  ",a,m[2],m[3],cl,cd))
    for g in G;r=rows(g);c=at(r,a,1,2);d=at(r,a,1,3);e=at(r,cl,2,3);print(@sprintf("%+7.4f %+6.1f%% %+6.1f%%               ",cl-c,100(cd/d-1),100(cd/e-1)));end;println()
end
