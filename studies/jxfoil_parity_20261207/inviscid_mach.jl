# Mach number (stage 2), inviscid: JXfoil's C_L, C_m and the largest surface Cp difference against XFOIL's CPWR file at 4 deg.
#   julia --startup-file=no --project=<JXfoil> inviscid_mach.jl <sections dir> <dir of XFOIL's inv_<section>_<Mach>.cp files>
using JXfoil, Printf
for s in ("n12", "n66", "c9"), m in (0.3, 0.5, 0.7)
    af = load_airfoil(joinpath(ARGS[1], s * ".dat"))
    for a in (0.0, 2.0, 4.0)
        r = solve_inviscid_case(af, a; mach = m)
        @printf("%s M %s a %6.3f CL %8.4f Cm %8.4f\n", s, m, a, r.cl, r.cm_c4)
        if a == 4.0 && length(ARGS) > 1
            f = joinpath(ARGS[2], "inv_$(s)_$(m).cp")
            cpx = [parse(Float64, split(l)[end]) for l in eachline(f) if !startswith(strip(l), "#") && !isempty(strip(l))]
            length(cpx) == length(r.cp) ? @printf("#   surface Cp at 4 deg: largest difference from XFOIL %.1e over %d nodes (lowest Cp %.3f)\n", maximum(abs.(cpx .- r.cp)), length(cpx), minimum(r.cp)) :
                println("#   Cp node counts differ: ", length(cpx), " ", length(r.cp))
        end
    end
end
