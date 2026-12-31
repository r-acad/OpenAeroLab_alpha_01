# NACA 0012 with its rear edge opened to a base of b chords.   make_base.jl <b> <out.dat>
b=parse(Float64,ARGS[1]);t0=0.2969-0.1260-0.3516+0.2843-0.1036;y(x)=0.6*(0.2969*sqrt(x)-0.1260x-0.3516x^2+0.2843x^3-0.1036x^4-t0*x)+b/2*x
x=[0.5*(1-cospi(i/200)) for i in 0:200];open(ARGS[2],"w") do io;println(io,"NACA 0012, base ",b);foreach(x->println(io,x," ",y(x)),reverse(x));foreach(x->println(io,x," ",-y(x)),x[2:end]);end
