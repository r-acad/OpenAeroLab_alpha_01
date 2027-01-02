# cylinder_in_channel.jl <output folder> key=value ... : the benchmark of Schaefer and Turek, a cylinder in a channel with a parabolic inflow, with the processor octree solver.
#   from the repository's folder:  julia --project=src/octree_q19 --threads=4 <this file> my_results name=m1 re=20 across=32
# dim=2: length 2.2, height 0.41, cylinder of diameter 0.1 at (0.2, 0.2), periodic across (`span` coarse cells); dim=3: length 2.5, square channel 0.41, cylinder at (0.5, 0.2) from side wall to side wall.
# across: coarse cells over the channel's height; levels: cell sizes, each half the one before, the finest around the cylinder; u: mean inflow speed in cells a step; time: in diameters over the mean speed.
# The solver's own inflow is uniform. Here the channel is given seven more columns of coarse cells in front (the last has its middle at the benchmark's inflow plane), and they are set after every step to the parabola
# (speed, its gradient, the density just behind them); what that density does beyond its slow mean is let out as a sound wave. Seven, because the transfer to finer cells behind them reads up to three columns back, and the first one is spoilt by the solver's uniform inflow.
using OctreeQ19, Printf; const G = OctreeQ19; const OUT = ARGS[1]; mkpath(OUT)
const K = Dict("name" => "run", "re" => "20", "dim" => "2", "across" => "32", "levels" => "3", "u" => "0.04", "time" => "40", "sigma" => "0.98", "sgs" => "none", "span" => "4", "length" => "", "every" => "4", "field" => "0", "precision" => "32"); for a in ARGS[2:end]; k, v = split(a, "="); haskey(K, k) || error("unknown key ", k); K[k] = v; end
num(k) = parse(Float64, K[k]); const DIM = Int(num("dim")); const H = .41; const D = .1; const RE = num("re"); const NL = Int(num("levels")); const N = Int(num("across")); const DX1 = H/N; const DXF = DX1/2^(NL - 1); const UL = num("u"); const T = K["precision"] == "64" ? Float64 : Float32
const NSET = 7; const OFF = (NSET - .5)*DX1; const XC = OFF + (DIM == 2 ? .2 : .5); const YC = .2; const LEN = isempty(K["length"]) ? (DIM == 2 ? 2.2 : 2.5) : num("length"); const LX = 2round(Int, (LEN + OFF)/DX1/2)*DX1; const LZ = DIM == 2 ? num("span")*DX1 : H
"Cylinder along z from a to b, closed, outward; polygon of the circle's area."
function cylinder(a, b; n=360); R = D/2*sqrt(2pi/n/sin(2pi/n)); p(i, z) = (XC + R*cos(2pi*i/n), YC + R*sin(2pi*i/n), z); t = G.Tri[]; for i in 0:n-1; push!(t, (p(i, a), p(i+1, a), p(i+1, b)), (p(i, a), p(i+1, b), p(i, b)), ((XC, YC, a), p(i+1, a), p(i, a)), ((XC, YC, b), p(i, b), p(i+1, b))); end; t; end
box(l, x0, x1, y0, y1) = G.Region(:box, l; lo=(x0, y0, -1.), hi=(x1, y1, 2.)); const REG = [box(2, XC - .12, XC + .9, .03, .38); [box(l, XC - .075 - .01*(NL - l), XC + .25, .11 - .01*(NL - l), .30 + .01*(NL - l)) for l in 3:NL]]
const SPEC = G.MeshSpec(domain=(LX, H, LZ), periodic=(false, false, DIM == 2), levels=NL, dx_finest=DXF, faces=DIM == 2 ? (:inlet, :outlet, :noslip, :noslip, :periodic, :periodic) : (:inlet, :outlet, :noslip, :noslip, :noslip, :noslip), regions=REG)
const TRI = DIM == 2 ? cylinder(-LZ, 2LZ) : cylinder(-.05, LZ + .05); const MESH = G.generate(TRI, SPEC); const NU = UL*D/DXF/RE; const CFG = G.test_case_config(SPEC; nu_lattice=NU, u_lattice=UL, velocity=1., hrr_sigma=num("sigma"), sgs=Symbol(K["sgs"]), precision=T); const ST = G.State(MESH, CFG, T)
q(s) = s <= 0 || s >= H ? 0. : 4s*(H - s)/H^2; speed(y, z) = DIM == 2 ? 1.5UL*q(y) : 2.25UL*q(y)*q(z)      # the mean over the section is UL
G.initialise!(ST, p -> (1., speed(p[2], p[3])*(hypot(p[1] - XC, p[2] - YC) < D ? .5 : 1.), 1e-3UL*sin(20p[1]), 0.))
const L1 = MESH.levels[1]; const IN = Tuple{Int,Int,Float64,Float64}[]; const C3 = Tuple{Int,Int,Int}[]
for o in 1:L1.nocts, k in 1:8; L1.kind[k, o] == G.K_FLUID || continue; p = G.slot_centre(L1, G.slot_id(k, o)); p[1] < NSET*DX1 && push!(IN, (k, o, p[2], p[3])); end
length(IN) == NSET*N*round(Int, LZ/DX1) || error("finer cells reach into the inflow columns")
for j in 1:N, m in 1:round(Int, LZ/DX1); l, s = G.locate_leaf(MESH, ((NSET + .3)*DX1, (j - .7)*DX1, (m - .7)*DX1)); push!(C3, (l, G.slot_k(s), G.slot_oct(s))); end
const TAU1 = one(T)/ST.levels[1].omega; slow = 1.; const BLEND = 1/(4LX/DX1*sqrt(3.))      # the slow mean forgets over four runs of sound through the channel
const SHAPE = [(T(speed(y, z)/UL), T((speed(y + DX1/2, z) - speed(y - DX1/2, z))/UL), T((speed(y, z + DX1/2) - speed(y, z - DX1/2))/UL)) for (_, _, y, z) in IN]
function inflow!()
    S = ST.levels[1]; r = sum(Float64(ST.levels[l].rho[k, o]) for (l, k, o) in C3)/length(C3); global slow += BLEND*(r - slow); um = T(UL - (r - slow)/sqrt(3)); rho = T(r)
    for (n, (k, o, _, _)) in enumerate(IN); a, by, bz = SHAPE[n]; u = um*a; c = -rho*TAU1/T(3); f = G.rebuild(rho, u, T(0), T(0), (T(0), T(0), T(0), c*um*by, c*um*bz, T(0)), ST.levels[1].omega); for i in 1:G.Q; S.f[k, i, o] = f[i]; end; S.u[k, 1, o] = u; S.u[k, 2, o] = 0; S.u[k, 3, o] = 0; S.rho[k, o] = rho; end
end
"Value of the density field (or speed component c) at a point, linear between cell centres of the finest level in x and y."
function at(x, y; c=0); z = LZ/2 + .3DXF; i = x/DXF - .5; j = y/DXF - .5; a = floor(i); b = floor(j); v(m, n) = ((l, s) = G.locate_leaf(MESH, ((m + .5)*DXF, (n + .5)*DXF, z)); l == 0 ? NaN : (S = ST.levels[l]; k = G.slot_k(s); o = G.slot_oct(s); Float64(c == 0 ? S.rho[k, o] : S.u[k, c, o]))); (1-i+a)*(1-j+b)*v(a, b) + (i-a)*(1-j+b)*v(a+1, b) + (1-i+a)*(j-b)*v(a, b+1) + (i-a)*(j-b)*v(a+1, b+1); end
"Pressure at the cylinder's front (s = -1) and rear (s = 1), carried to the wall by a parabola through three points."
wallp(s) = (p(m) = at(XC + s*(D/2 + m*DXF), YC)/3/UL^2; 35/8*p(1.5)*1. - 21/4*p(2.5) + 15/8*p(3.5))
function main()
    per = D/DX1/UL; n = round(Int, num("time")*per); ev = Int(num("every")); t0 = time(); cells = MESH.counts["fluid_total"]; work = MESH.counts["work_W"]; ff = G.force_factor(ST)/CFG.flow.density*2/(D*LZ)
    @printf("%s: Re %g, %d x %d x %d coarse cells, %d sizes, %.1f cells a diameter, %d cells, %d updates a coarse step; viscosity %.5f, relaxation time %.4f to %.4f; %d coarse steps\n", K["name"], RE, round(Int, LX/DX1), N, round(Int, LZ/DX1), NL, D/DXF, cells, work, NU, 3NU + .5, TAU1, n); flush(stdout)
    open(joinpath(OUT, K["name"]*"_history.csv"), "w") do io; println(io, "time,drag,lift,side,pressure_difference,inflow_density")
        for s in 1:n; c = s % ev == 0; G.advance!(ST; collect=c); inflow!(); c || continue; F = ST.forces .* ff; dp = wallp(-1) - wallp(1); @printf(io, "%.5f,%.6f,%.6f,%.6f,%.6f,%.7f\n", s/per, F[1], F[2], F[3], dp, slow); all(isfinite, F) || error("blew up at ", s/per)
            s % (n ÷ 20 ÷ ev*ev) == 0 && (@printf("  time %6.2f  drag %.5f  lift %+.5f  pressure difference %.5f  %.1f million updates a second\n", s/per, F[1], F[2], dp, s*work/(time() - t0)/1e6); flush(stdout); flush(io)); end; end
    open(joinpath(OUT, K["name"]*"_run.csv"), "w") do io; println(io, "name,re,dim,across,sizes,cells_per_diameter,cells,updates_per_step,steps,u,sigma,eddy_model,precision,seconds"); println(io, join((K["name"], RE, DIM, N, NL, round(D/DXF; digits=3), cells, work, n, UL, num("sigma"), K["sgs"], K["precision"], round(time() - t0; digits=1)), ",")); end
    if K["field"] != "0"; h = DXF*parse(Float64, K["field"]); nx = floor(Int, LX/h); ny = floor(Int, H/h); A = fill(NaN32, nx, ny, 4); for j in 1:ny, i in 1:nx; l, s = G.locate_leaf(MESH, ((i - .5)*h, (j - .5)*h, LZ/2 + .3DXF)); l == 0 && continue; Lv = MESH.levels[l]; k = G.slot_k(s); o = G.slot_oct(s); Lv.kind[k, o] == G.K_FLUID || continue; S = ST.levels[l]; g = G.velocity_gradient(Lv, S.u, k, o); A[i, j, :] .= (S.u[k, 1, o]/UL, S.u[k, 2, o]/UL, (S.rho[k, o] - 1)/3/UL^2, (g[2] - g[4])/UL*D/Lv.dx); end
        open(joinpath(OUT, K["name"]*"_field.bin"), "w") do io; write(io, Int64[nx, ny], Float64[h, OFF], A); end; end
    println("done ", K["name"], " ", round(time() - t0; digits=1), " s")
end
main()
