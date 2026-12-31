xs = [0.5*(1 - cospi(i/200)) for i in 0:200]; y(x) = 0.6*(0.2969*sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4) + 0.005x
open(ARGS[1], "w") do io
    println(io, "opened NACA 0012, 1 % base"); foreach(x -> println(io, x, " ", y(x)), reverse(xs)); foreach(x -> println(io, x, " ", -y(x)), xs[2:end])
end
