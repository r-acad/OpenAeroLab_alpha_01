# the NACA 0009 (closed edge), upper trailing edge -> nose -> lower trailing edge
using Printf
t=0.12;yt(x)=5t*(0.2969sqrt(x)-0.1260x-0.3516x^2+0.2843x^3-0.1036x^4)
x=[(1+cos(pi*k/200))/2 for k in 0:200]
open("sections/n0012_401.dat","w") do io;println(io,"NACA0012");for q in x;@printf(io,"%.12f %.12f\n",q,q==1 ? 0. : yt(q));end;for q in reverse(x)[2:end];@printf(io,"%.12f %.12f\n",q,q==1 ? 0. : -yt(q));end;end
