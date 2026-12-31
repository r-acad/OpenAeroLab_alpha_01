# hbox_layer.jl: the mean layer of inflow.jl for the reader (no box solver needed)
module HBox; uplus(yp) = log1p(.4yp)/.4 + 7.8*(1 - exp(-yp/11) - yp/11*exp(-.33yp)); end
for e in Meta.parseall(read(joinpath(@__DIR__, "inflow.jl"), String)).args; e isa Expr && e.head in (:function, :(=), :macrocall) && occursin("function layer(", string(e)) && eval(e.head == :macrocall ? e.args[end] : e); end
