# W1.10 battery, descriptive diagnostic of B5 (after the reading, not a registered check): why the tripped NACA 66(mod)-312 keeps only
# 38 % of its inviscid flap increment while the 65(2)-415 keeps 77 %. Native XFOIL, the parity wrapper's commands for one cold point
# at alpha 0 plus DUMP; prints the trailing-edge boundary-layer state at flap 0 and 5 deg for chain links c0, c2, c3 and c6.
#   julia --startup-file=no b5_boundary_layer.jl <sections dir> <work dir (scratch)> > out/B5_boundary_layer.txt
using Printf
const XFEXE = normpath(joinpath(@__DIR__, "..", "..", "Xfoil_code_2026_10_18_BASELINE", "SCRATCH", "build", "bin", "xfoil.exe"))
sdir, wdir = ARGS[1], ARGS[2]; mkpath(wdir)
function dump(file, re, xu, xl, tag)
    out = joinpath(wdir, tag * ".dump")
    cp(joinpath(sdir, file), joinpath(wdir, file); force = true)
    cmds = "LOAD $file\n\nPANE\nOPER\nVISC $(@sprintf("%.0f", re))\nMACH 0.15\nITER 400\nVPAR\nXTR $xu $xl\n\nALFA 0\nDUMP $tag.dump\n\nQUIT\n"
    log = read(pipeline(Cmd(`$XFEXE`; dir = wdir, ignorestatus = true); stdin = IOBuffer(cmds), stderr = devnull), String)
    write(joinpath(wdir, tag * ".log"), log)
    cl = (m = collect(eachmatch(r"CL\s*=\s*(-?\d*\.\d+)", log)); isempty(m) ? NaN : parse(Float64, m[end][1]))
    conv = !occursin("VISCAL:  Convergence failed", log)     # the initial MRCHUE/MRCHDU messages are XFOIL's inverse march, not a failure
    rows = [parse.(Float64, split(l)[1:8]) for l in eachline(out) if !startswith(strip(l), "#") && length(split(l)) >= 8]
    ile = argmin([r[2] for r in rows])                       # DUMP order: upper surface from the trailing edge, lower surface, wake
    up = rows[1:ile]; lo = Vector{Vector{Float64}}()
    for r in rows[ile:end]; r[2] > 1.0001 && break; push!(lo, r); end
    sep(side) = (k = findfirst(r -> r[2] > 0.3 && r[7] < 0, side); k === nothing ? NaN : side[k][2])
    te_u = up[1]; te_l = lo[end]
    (; cl, conv, thu = te_u[6], thl = te_l[6], hu = te_u[8], hl = te_l[8], dsu = te_u[5], dsl = te_l[5],
       sepu = sep(sort(up; by = r -> r[2])), sepl = sep(lo), cfu_min = minimum(r[7] for r in up if r[2] > 0.5))
end
println("# columns: C_L; VISCAL converged; trailing-edge momentum thickness theta, shape factor H and displacement thickness dstar on each side;")
println("# first x/c (beyond 0.3) with C_f < 0 on each side; smallest upper-surface C_f beyond x/c 0.5")
for (lab, f0, f5, re, xu, xl) in (("c0 n66 Re 3e6 XTR 0.01", "n66.dat", "n66_f5.dat", 3.0e6, 0.01, 0.01),
                                  ("c2 n66 free", "n66.dat", "n66_f5.dat", 3.0e6, 1.0, 1.0),
                                  ("c3 65(2)-415 Re 2.2e6 XTR 0.01", "n652415.dat", "n652415_f5.dat", 2.2e6, 0.01, 0.01),
                                  ("c6 65(2)-415 free", "n652415.dat", "n652415_f5.dat", 2.2e6, 1.0, 1.0))
    println("== ", lab)
    for (fl, f) in (("flap 0", f0), ("flap 5", f5))
        r = dump(f, re, xu, xl, replace(lab[1:2] * "_" * fl, " " => ""))
        @printf("  %s: C_L %.4f converged %s | TE upper theta %.5f H %.3f dstar %.5f | TE lower theta %.5f H %.3f dstar %.5f | Cf<0 from x/c upper %s lower %s | min Cf upper (x>0.5) %.5f\n",
                fl, r.cl, r.conv, r.thu, r.hu, r.dsu, r.thl, r.hl, r.dsl, isnan(r.sepu) ? "none" : @sprintf("%.3f", r.sepu),
                isnan(r.sepl) ? "none" : @sprintf("%.3f", r.sepl), r.cfu_min)
    end
end
