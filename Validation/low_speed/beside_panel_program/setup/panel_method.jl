# panel_method.jl : the panel method's side of this case; prints section, angle, converged, lift, drag and the places of transition on the upper and the lower side
#   julia --project=third_party/JXfoil Validation/low_speed/beside_panel_program/setup/panel_method.jl
using JXfoil
function run(section, re, upper, lower, angles; equations=:rfoil)
    println("NACA ", lpad(section, 4, '0'), ", Re ", re, ", strips ", upper, " and ", lower, ", equations ", equations)
    for a in angles
        r = solve_coupled_case_viscal(naca4_airfoil(section; n=161), a; reynolds=re, ncrit=9.0, xtr_top=upper, xtr_bot=lower, viscal_max_iter=100, model=BLModelParams(; equations))
        println(join((a, r.provenance.converged, round(r.cl, digits=5), round(r.cd, digits=6), round(r.top_xtr, digits=4), round(r.bot_xtr, digits=4)), "  "))
    end
end
run(12, 1.0e6, 1.0, 1.0, 7:0.5:12); run(12, 0.5e6, 1.0, 1.0, 0:9)          # natural transition
for equations in (:rfoil, :xfoil)
    run(6, 3.0e6, 0.01, 0.03, 3:0.25:5; equations); run(2412, 3.0e6, 0.01, 0.03, 1:0.5:9; equations); run(4412, 3.0e6, 0.01, 0.03, 8:0.25:11; equations)
end
