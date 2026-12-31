# picture.jl: outlines of the present section and the two shapes of the scan, no flap (SVG)
include("model.jl")
let g(z)=(X0,Y0.+SC.*sum(z[j].*MODES[j] for j in 1:NM)),S=[("present section",(X0,Y0),"#8a8f98"),("stands ±0.30°, same thickness",g(vec(readdlm("results/d_030.z"))),"#2a78d6"),("stands ±0.50°, thinner",g(vec(readdlm("results/d_050_thickness_x_085.z"))),"#1baf7a")]
    io=open("results/shapes.svg","w");W=1500;println(io,"<svg xmlns='http://www.w3.org/2000/svg' width='$W' height='900' font-family='Segoe UI, Arial' font-size='22'><rect width='$W' height='900' fill='#fcfcfb'/>")
    pt(x,y,x0,y0,s)=@sprintf("%.1f,%.1f",x0+s*x,y0-s*y)
    for (n,(x,y),c) in S;println(io,"<polyline points='",join([pt(x[i],y[i],70,250,1360) for i in eachindex(x)]," "),"' fill='none' stroke='$c' stroke-width='2.5'/>");end
    println(io,"<text x='70' y='60' fill='#0b0b0b' font-size='28'>Hydrofoil section without flap</text><text x='70' y='460' fill='#0b0b0b' font-size='28'>Nose, first 8 % of the chord</text><clipPath id='c'><rect x='70' y='480' width='1360' height='400'/></clipPath><g clip-path='url(#c)'>")
    for (n,(x,y),c) in S;println(io,"<polyline points='",join([pt(x[i],y[i],80,690,8000) for i in eachindex(x) if x[i]<.2]," "),"' fill='none' stroke='$c' stroke-width='2.5'/>");end;println(io,"</g>")
    for (i,(n,_,c)) in enumerate(S);println(io,"<rect x='$(620+0)' y='$(40+32(i-1)-14)' width='30' height='6' fill='$c'/><text x='665' y='$(40+32(i-1)-2)' fill='#52514e'>$n</text>");end;println(io,"</svg>");close(io);end
