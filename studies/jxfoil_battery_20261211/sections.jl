# W1.10 battery (11 Dec 2026): the coordinate files read by both codes (REGISTRATION.md section 2.0) and the flapped outlines of
# JXfoil's deflect_flap (A4, B4, B5). XFOIL's own NACA 0012 (sections/n0012.dat) and its GDES FLAP outlines are written by
# run_battery.jl through the executable; this script writes the rest.
#   julia --startup-file=no --project=<public>/third_party/JXfoil sections.jl <sections dir> <private tools/naca66mod312_a08.dat>
using JXfoil, Printf
dir = ARGS[1]; n66src = ARGS[2]

function write_dat(file, name, x, y)
    open(file, "w") do io
        println(io, name)
        for k in eachindex(x); @printf(io, "%12.8f %12.8f\n", x[k], y[k]); end
    end
end

# NACA 65(2)-415, TN 2149 Table 1 (percent chord, as printed), sharp trailing edge
up = [0 0; 0.313 1.208; 0.542 1.480; 1.016 1.900; 2.231 2.680; 4.697 3.863; 7.184 4.794; 9.682 5.578; 14.697 6.842; 19.726 7.809;
      24.764 8.550; 29.807 9.093; 34.854 9.455; 39.903 9.639; 44.953 9.617; 50.000 9.374; 55.043 8.910; 60.079 8.260; 65.106 7.462;
      70.124 6.542; 75.131 5.532; 80.126 4.447; 85.109 3.320; 90.080 2.175; 95.040 1.058; 100.000 0]
lo = [0 0; 0.687 -1.008; 0.958 -1.200; 1.484 -1.472; 2.769 -1.936; 5.303 -2.599; 7.816 -3.098; 10.318 -3.510; 15.303 -4.150;
      20.274 -4.625; 25.236 -4.970; 30.193 -5.205; 35.146 -5.335; 40.097 -5.355; 45.047 -5.237; 50.000 -4.962; 54.957 -4.530;
      59.921 -3.976; 64.894 -3.342; 69.876 -2.654; 74.869 -1.952; 79.874 -1.263; 84.891 -0.628; 89.920 -0.107; 94.960 0.206; 100.000 0]
# leading-edge circle: radius 1.505 % c, centre on the line of slope 0.168 through the nose; the nose (0,0) lies on it. Three points
# on each side between the nose and the first printed station, equally spaced in angle (with the nose: 7 points on the circle).
r = 1.505; phi = atan(0.168); cx, cy = r * cos(phi), r * sin(phi)
ang(p) = atan(p[2] - cy, p[1] - cx)
a_up = mod(ang(up[2, :]), 2pi); a_le = mod(ang([0.0, 0.0]), 2pi); a_lo = mod(ang(lo[2, :]), 2pi)
arc_up = [a_up + (a_le - a_up) * k / 4 for k in 1:3]          # between the first upper station and the nose
arc_lo = [a_le + (a_lo - a_le) * k / 4 for k in 1:3]          # between the nose and the first lower station
circ(a) = (cx + r * cos(a), cy + r * sin(a))
xs = Float64[]; ys = Float64[]
for k in size(up, 1):-1:2; push!(xs, up[k, 1]); push!(ys, up[k, 2]); end          # upper: trailing edge -> first station
for a in arc_up; p = circ(a); push!(xs, p[1]); push!(ys, p[2]); end
push!(xs, 0.0); push!(ys, 0.0)
for a in arc_lo; p = circ(a); push!(xs, p[1]); push!(ys, p[2]); end
for k in 2:size(lo, 1); push!(xs, lo[k, 1]); push!(ys, lo[k, 2]); end              # lower: first station -> trailing edge
write_dat(joinpath(dir, "n652415.dat"), "NACA 65(2)-415 TN2149 Table 1", xs ./ 100, ys ./ 100)
@printf("n652415.dat: %d points; nose circle centre (%.5f, %.5f) %% c, angles up %.2f, le %.2f, lo %.2f deg; first stations at r %.4f / %.4f\n",
        length(xs), cx, cy, rad2deg(a_up), rad2deg(a_le), rad2deg(a_lo), hypot(up[2,1]-cx, up[2,2]-cy), hypot(lo[2,1]-cx, lo[2,2]-cy))

# NACA 66(mod)-312 a=0.8: the private tools file (A2's section), numeric rows in the file's order (upper TE -> nose -> lower TE)
rows = [parse.(Float64, split(l)[1:2]) for l in eachline(n66src) if !startswith(strip(l), "#") && !isempty(strip(l)) && tryparse(Float64, split(l)[1]) !== nothing]
write_dat(joinpath(dir, "n66.dat"), "NACA 66(mod)-312 a=0.8 (tools/naca66mod312_a08.dat)", [p[1] for p in rows], [p[2] for p in rows])
@printf("n66.dat: %d points\n", length(rows))

# JXfoil's flapped outlines (deflect_flap, arc = :xfoil, hinge x/c 0.75 at y/t 0.5)
for s in ("n0012", "n652415", "n66"), d in (5, -5, 10)
    af = load_airfoil(joinpath(dir, s * ".dat"))
    f = deflect_flap(af, 0.75, Float64(d); arc = :xfoil, yhinge = 0.5)
    tag = d < 0 ? "m$(abs(d))" : "$(d)"
    write_dat(joinpath(dir, "$(s)_f$(tag).dat"), "$(af.name) flap 0.75 $(d) deg (JXfoil deflect_flap)", f.x, f.y)
    @printf("%s_f%s.dat: %d points, trailing-edge nodes (%.6f, %.6f) and (%.6f, %.6f)\n", s, tag, length(f.x), f.x[1], f.y[1], f.x[end], f.y[end])
end
# B4's descriptive hinge-height sensitivity: the 65(2)-415 at +5 deg with the hinge at y/t 0.3 and 0.7
for yt in (0.3, 0.7)
    af = load_airfoil(joinpath(dir, "n652415.dat"))
    f = deflect_flap(af, 0.75, 5.0; arc = :xfoil, yhinge = yt)
    tag = yt == 0.3 ? "y03" : "y07"
    write_dat(joinpath(dir, "n652415_f5_$(tag).dat"), "$(af.name) flap 0.75 5 deg hinge y/t $(yt) (JXfoil deflect_flap)", f.x, f.y)
    @printf("n652415_f5_%s.dat: %d points, trailing-edge nodes (%.6f, %.6f) and (%.6f, %.6f)\n", tag, length(f.x), f.x[1], f.y[1], f.x[end], f.y[end])
end
