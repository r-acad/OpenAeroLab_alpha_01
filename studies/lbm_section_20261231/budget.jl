# budget.jl <name> <from> <to> [level]: does the box add or lose momentum of its own? Mean balance along x in the stored means: d<uu>/dx + d<uw>/dz + dp/dx, gathered over the height from h0 to h1 over the wall and over pieces of the wall's length.
# What is left must be the small stress the cells do not resolve (at h1 minus at h0). Units: thousandths of U^2, the same as the shear in layer.jl
using Printf; const NAME = ARGS[1]; include("runs.jl"); t1, t2 = parse.(Float64, ARGS[2:3]); l = length(ARGS) > 3 ? parse(Int, ARGS[4]) : length(L); a = L[l]; S = Float64.(mean_(a, t1, t2)); M = a.M; U = a.U
r(i, k) = 1 + S[i, k, 4]; wall(i) = (a.zl[i] + a.zl[i+1])/2; X(i) = a.x0 + (i - .5)/M
full(i, k) = a.vol[i, k] > .999 && a.vol[i-1, k] > .999 && a.vol[i+1, k] > .999 && a.vol[i, k-1] > .999
Rx(i, k) = (r(i+1, k)*S[i+1, k, 5] - r(i-1, k)*S[i-1, k, 5] + r(i, k+1)*S[i, k+1, 8] - r(i, k-1)*S[i, k-1, 8] + (S[i+1, k, 4] - S[i-1, k, 4])/3)/2
Mass(i, k) = (r(i+1, k)*S[i+1, k, 1] - r(i-1, k)*S[i-1, k, 1] + r(i, k+1)*S[i, k+1, 3] - r(i, k-1)*S[i, k-1, 3])/2
edges = [.47, .49, .51, .53, .55, .57, .59, .61, .64, .67, .70, .74, .78, .82, .86, .90, .93]; H = (.004, .006, .010, .015, .025, .04, .07)
println("$NAME, level $l ($(round(Int, M)) cells a chord), $t1 to $t2; what is left of the balance along x, thousandths of U^2, between the heights (chords over the wall); last: the largest resolved shear; mass: volume made per length over the whole height, thousandths of U")
@printf("%-13s", "x"); for j in 1:length(H)-1; @printf(" %5.3f-%5.3f", H[j], H[j+1]); end; println("   shear   mass")
for e in 1:length(edges)-1; I = [i for i in 3:a.nx-2 if edges[e] <= X(i) < edges[e+1]]; length(I) > 5 || continue; @printf("%.2f to %.2f ", edges[e], edges[e+1])
    for j in 1:length(H)-1; s = 0.; for i in I, k in 3:a.nz-6; h = (k - .5 - wall(i))/M; H[j] <= h < H[j+1] && full(i, k) && (s += Rx(i, k)); end; @printf(" %11.2f", 1e3*s/length(I)/U^2); end
    sh = sum(maximum(-(S[i, k, 8] - S[i, k, 1]*S[i, k, 3]) for k in 3:a.nz-6 if a.vol[i, k] > .999) for i in I)/length(I); m = sum(Mass(i, k) for i in I, k in 3:a.nz-6 if H[1] <= (k - .5 - wall(i))/M < H[end] && full(i, k))/length(I); @printf("  %6.2f %6.2f\n", 1e3*sh/U^2, 1e3*m/U); end
