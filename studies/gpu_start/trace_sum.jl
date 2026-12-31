# The slowest entries of a --trace-compile-timing file, and its sum.
r=Tuple{Float64,String}[];for l in eachline(ARGS[1]);m=match(r"^#=\s*([\d.]+) ms\s*=#\s*(.*)$",l);m===nothing || push!(r,(parse(Float64,m[1]),m[2]));end
sort!(r;rev=true);println(length(r)," entries, ",round(sum(first,r)/1000;digits=1)," s");foreach(x->println(lpad(round(x[1]),7)," ms  ",first(x[2],210)),first(r,28))
