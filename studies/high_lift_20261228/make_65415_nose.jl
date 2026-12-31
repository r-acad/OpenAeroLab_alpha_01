# make_65415_nose.jl : the NACA 65(2)-415 with its 25 % control at 10, 15 and 20 degrees and the control's nose round about the hinge (29 Dec 2026, asked by the user).
# The first shapes (n65415_d*.dat, make_65415.jl) closed the upper side with an arc that began straight above the hinge: corners of 11 to 12 degrees at both ends of it.
# Hinge on the lower surface at 0.75 c (Figure 3a of NACA TN 2149); nose radius = distance from the hinge to the upper surface. Run from the private root with --project=<branch hinge-spacing>/third_party/JXfoil
using JXfoil,Printf
const V="validation/high_lift_20261228/sections"
r=[parse.(Float64,split(l)) for l in readlines("$V/n65415_d0.dat")[2:end] if !isempty(strip(l))];af=Airfoil("NACA 65(2)-415",first.(r),last.(r));q=flap_nose(af,0.75;yhinge=0.0)
@printf("hinge (%.5f, %.5f), nose radius %.5f chord, meets the upper surface at (%.5f, %.5f)\n",q.hinge...,q.upper_radius,q.upper_foot...)
for d in (10,15,20)
    g=deflect_flap(af,0.75,d;arc=:tangent,yhinge=0.0,narc=24,merge=0.1);f="$V/n65415_d$(d)n.dat"
    open(f,"w") do io;println(io,"NACA 65(2)-415 flap $d round nose");for (a,b) in zip(g.x,g.y);@printf(io,"%.10f %.10f\n",a,b);end;end
    @printf("%2d deg: %d nodes, shortest side %.1e, trailing edge at (%.5f, %.5f)\n",d,length(g.x),minimum(hypot.(diff(g.x),diff(g.y))),g.x[1],g.y[1])
end
