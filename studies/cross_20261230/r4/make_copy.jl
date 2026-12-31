# A disposable copy of the low-speed solver whose containers also take dual numbers. Only type bounds change; every replacement is counted.
#   julia --startup-file=no make_copy.jl <solver folder (…/solvers/pbcav_s1030)> <target folder>
src, dst = ARGS
ispath(dst) && error("the target exists: $dst")
mkpath(dst); cp(joinpath(src, "src"), joinpath(dst, "src"))
p(f) = joinpath(dst, "src", "pbcav", f)
function rep(f, prs...)
    s = read(p(f), String)
    for (a, b, n) in prs
        k = length(findall(a, s)); k == n || error("$f: \"$a\" found $k times, expected $n")
        s = replace(s, a => b)
    end
    chmod(p(f), 0o644); write(p(f), s)
end
rep("state.jl", ("AbstractArray{Float64,3}", "AbstractArray{<:Real,3}", 2))
rep("assemble_system.jl", ("struct LSQGeom{V<:AbstractVector{Float64}}", "struct LSQGeom{V<:AbstractVector{<:Real}}", 1), ("struct FaceSystem{V<:AbstractVector{<:AbstractFloat}}", "struct FaceSystem{V<:AbstractVector{<:Real}}", 1))
rep("bc.jl", ("VF<:AbstractVector{Float64}", "VF<:AbstractVector{<:Real}", 1))
rep("freeair.jl", ("struct LoadsWork{V<:AbstractVector{Float64}", "struct LoadsWork{V<:AbstractVector{<:Real}", 1))
rep("pimple.jl", ("lsq::LSQGeom{V}", "lsq::LSQGeom", 1))
rep("turbulence.jl", ("where {T<:AbstractFloat}", "where {T<:Real}", 5))                 # the point functions; mixed arguments are promoted in residual.jl
println("copied to $dst")
