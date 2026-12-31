# cad_picture.jl: cad/hydrofoil_C.html, the section at 500 mm with its six flap positions; drawn to scale from the point files
using Printf
rd(f)=[Tuple(parse.(Float64,split(l))[1:2]) for l in eachline(f) if occursin(r"^\s*-?\d",l)]
const N=[(500p[1],500p[2]) for p in rd("spline/c25b.dat")][1:6:end];const P=[rd("cad/position_$(k)_points.dat")[1:3:end] for k in 1:6]
const C=[split(l,',') for l in readlines("cad/hydrofoil_C_positions.csv")[2:end]]
poly(P,X,Y,s;kw)="<polyline points=\""*join((@sprintf("%.2f,%.2f",X+s*p[1],Y-s*p[2]) for p in P)," ")*"\" $kw/>"
io=IOBuffer();print(io,"""<!doctype html><meta charset=utf-8><style>body{margin:0;background:#fff;overflow:hidden}text{font-family:Segoe UI,Arial;fill:#222}.s{fill:#555}</style><svg xmlns="http://www.w3.org/2000/svg" width="1500" height="1130" viewBox="0 0 1500 1130"><text x="50" y="50" font-size="27" font-weight="600">Hydrofoil section C at 500 mm chord, with its six flap positions</text><text x="50" y="82" font-size="18" class="s">Drawn to scale. Shaded: the section in the drawing file. Thickness 49.9 mm (10.0 %). The flap is a smooth bend between 330 and 420 mm.</text>""")
s=2.78;X,Y=55.,240.;print(io,"<rect x=\"$(X+330s)\" y=\"125\" width=\"$(90s)\" height=\"230\" fill=\"#eef3fa\"/><text x=\"$(X+375s)\" y=\"146\" font-size=\"16\" text-anchor=\"middle\" class=\"s\">bend</text>",poly(N,X,Y,s;kw="fill=\"#cfd8e3\" stroke=\"#2b3a4d\" stroke-width=\"1.5\""))
for k in (1,6);print(io,poly(P[k],X,Y,s;kw="fill=\"none\" stroke=\"$(k==1 ? "#2a78d6" : "#c2410c")\" stroke-width=\"2\""));end
for q in 0:100:500;print(io,"<line x1=\"$(X+q*s)\" x2=\"$(X+q*s)\" y1=\"357\" y2=\"365\" stroke=\"#777\"/><text x=\"$(X+q*s)\" y=\"385\" font-size=\"16\" text-anchor=\"middle\" class=\"s\">$q$(q==500 ? " mm" : "")</text>");end
s2=7.4;X2=60-330s2;Y2=725.;print(io,"<text x=\"50\" y=\"440\" font-size=\"21\" font-weight=\"600\">The rear part, enlarged, with all six positions</text><clipPath id=\"c\"><rect x=\"50\" y=\"455\" width=\"1430\" height=\"360\"/></clipPath><g clip-path=\"url(#c)\">",poly(N,X2,Y2,s2;kw="fill=\"#e6ebf1\" stroke=\"#8a97a6\" stroke-width=\"1.2\""))
col=("#2a78d6","#0f8a7e","#8a5cd1","#4a9c2d","#b45309","#c2410c");for k in 1:6;print(io,poly(P[k],X2,Y2,s2;kw="fill=\"none\" stroke=\"$(col[k])\" stroke-width=\"1.8\""));end;print(io,"</g>")
lab=sort([(Y2-s2*(P[k][1][2]+P[k][end][2])/2,X2+s2*P[k][1][1],k) for k in 1:6]);yl=Float64[];for t in lab;push!(yl,isempty(yl) ? t[1] : max(t[1],yl[end]+21));end
for (t,yy) in zip(lab,yl);print(io,"<line x1=\"$(t[2]+3)\" y1=\"$(t[1])\" x2=\"$(t[2]+16)\" y2=\"$yy\" stroke=\"$(col[t[3]])\" stroke-width=\"2\"/><text x=\"$(t[2]+20)\" y=\"$(yy+5)\" font-size=\"16\">$(t[3])</text>");end
hd=("Condition","Lift coefficient","Flap (deg, + down)","Pitch of the drawing (deg)","Lowest allowed Cp","Room left at the lift","Room left, angle +0.25 deg");xs=(50,200,390,600,850,1050,1255)
for (h,x) in zip(hd,xs);print(io,"<text x=\"$x\" y=\"865\" font-size=\"17\" font-weight=\"600\">$h</text>");end;print(io,"<line x1=\"50\" x2=\"1480\" y1=\"876\" y2=\"876\" stroke=\"#999\"/>")
for (i,c) in enumerate(C);y=876+31i;for (v,x) in zip((c[1],c[2],c[5],c[7],c[4],c[8],c[10]),xs);print(io,"<text x=\"$x\" y=\"$y\" font-size=\"17\">$v</text>");end;end
print(io,"<text x=\"50\" y=\"1105\" font-size=\"16\" class=\"s\">Room left: how far the lowest pressure coefficient stays above the limit at which water starts to boil. Below zero, bubbles form. Lifts and depth are the published ones.</text></svg>");write("cad/hydrofoil_C.html",String(take!(io)))
