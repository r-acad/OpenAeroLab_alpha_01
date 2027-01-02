function points(file)   # two columns, header lines skipped, turned and scaled to chord 1 on the nose-to-tail line, upper side first
    q = [parse.(Float64, split(l)[1:2]) for l in eachline(file) if length(split(l)) >= 2 && all(t -> tryparse(Float64, t) !== nothing, split(l)[1:2])]
    k = findfirst(i -> q[i][1] - q[i-1][1] < -.5, 2:length(q)); k !== nothing && (q = vcat(reverse(q[1:k]), q[k+1][1:1] == q[1][1:1] && q[k+1][2] == q[1][2] ? q[k+2:end] : q[k+1:end]))
    x = first.(q); y = last.(q); xe = (x[1] + x[end]) / 2; ye = (y[1] + y[end]) / 2; i = argmax(hypot.(x .- xe, y .- ye)); c = hypot(xe - x[i], ye - y[i]); ca = (xe - x[i]) / c; sa = (ye - y[i]) / c
    X = ((x .- x[i]) .* ca .+ (y .- y[i]) .* sa) ./ c; Y = (-(x .- x[i]) .* sa .+ (y .- y[i]) .* ca) ./ c
    sum(Y[1:i]) / i < sum(Y[i:end]) / (length(Y) - i + 1) && (reverse!(X); reverse!(Y))
    return Airfoil(splitext(basename(file))[1], X, Y)
end
n4(c) = xfoil_naca4_airfoil(c; npan = 400)
