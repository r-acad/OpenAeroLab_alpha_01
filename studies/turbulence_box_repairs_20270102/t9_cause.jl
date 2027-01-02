using Printf
function wallfriction(f); open(f) do io; nx, nz, nb, _ = read!(io, zeros(Int64, 4)); M, U, x0, _, _, _ = read!(io, zeros(6)); read!(io, zeros(2nx + 2)); read!(io, zeros(Float32, 4nx*nz)); B = read!(io, zeros(Float32, nx, nz, 8, nb)); W = read!(io, zeros(Float32, 2nx, nb)); u = B[:, :, 1, nb]; q = [sum(u[i, :])/U for i in 1:nx]; (; x=[x0 + (i - .5)/M for i in 1:nx], c=2000 .* W[1:nx, nb] ./ U^2, q); end; end
function main(); R = ["main" => "results/main/results/runs/small.bin", "new" => "results/new/results/runs/small.bin", (n => "results/t9/results/runs/$n.bin" for n in ("main_i", "main_b", "new_i", "new_b"))...]
    for (n, f) in R; r = wallfriction(f); at(v, a) = v[argmin(abs.(r.x .- a))]; @printf("%-7s friction x 1000 at 0, 0.4, 0.7, 1.0, 1.3: %s   sum of the speed over the height at 0: %.3f, at 1: %.3f\n", n, join([@sprintf("%.4f", at(r.c, a)) for a in (0., .4, .7, 1., 1.3)], " "), at(r.q, 0.), at(r.q, 1.)); end
end
main()
