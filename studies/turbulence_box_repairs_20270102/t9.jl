# t9.jl: rule T9. Friction of the small hump (no patches, no made-up eddies, 1 chord, the whole box from -1.1 to 1.9) at the five places that the program prints, box-repairs against main, from the stored means of the last half chord.
using Printf
function last_friction(f); open(f) do io; nx, nz, nb, _ = read!(io, zeros(Int64, 4)); M, U, x0, _, _, _ = read!(io, zeros(6)); read!(io, zeros(2nx + 2)); read!(io, zeros(Float32, 4nx*nz)); skip(io, 4*nx*nz*8*nb); W = read!(io, zeros(Float32, 2nx, nb)); [x0 + (i - .5)/M for i in 1:nx], 2000 .* W[1:nx, nb] ./ U^2; end; end
function main(); (x, a) = last_friction("results/t9/results/runs/whole_new.bin"); (_, b) = last_friction("results/t9/results/runs/whole_main.bin"); d = a .- b; w = 0.
    for p in (-1., -.8, -.5, .4, 1.5); i = argmin(abs.(x .- p)); w = max(w, abs(d[i])); @printf("x/c %.1f: new %.4f, main %.4f, difference %+.4f\n", p, a[i], b[i], d[i]); end
    println("T9 largest difference at the five places ", round(w; digits=5), w <= .01 ? "  MET" : "  MISSED"); I = findall(>(.01), abs.(d)); println("along the whole wall more than 0.01 apart in ", length(I), " of ", length(d), " columns", isempty(I) ? "" : ": x/c $(round(x[I[1]]; digits=3)) to $(round(x[I[end]]; digits=3))")
end
main()
