# check_ani.jl: the further stress (ani) in the collision. (1) a wave of plain shear between two smooth walls: across it the pressure must carry Ca/2 (du/dz)^2, sign and size; (2) a uniform oblique stream stays as it is; (3) ani=0 gives the very same numbers as the frozen code without it
include("code/hbox.jl"); using .HBox, Printf; module Old; include("code_run1/hbox.jl"); end
flat(H; u2, ani...) = H.setup(; nx=12, ny=4, nz=36, zl=fill(2., 13), zu=fill(34., 13), nu=.02, friction=(false, false), sgs=:none, mix=0., u2, T=Float64, ani...)
A = .05; k = pi/32; f(x, z) = (A*cos(k*(z - 2)), 0., 0., 0.); n = 1500
run_(H; kw...) = (s = flat(H; u2=f, kw...); H.step!(s, n); s); s0 = run_(HBox); so = run_(Old.HBox); println(s0.fa == so.fa ? "pass" : "FAIL", " without it: the same numbers as the frozen code")
get_(s, d) = reshape(Array(s.ua), 12, 4, 36, 4)[6, 2, :, d]; amp = maximum(abs, get_(s0, 1)[3:34])
# switched on at once it starts a sound wave between the walls (wave length 32 cells, 55.4 steps a period), so both sides are means over ten periods
for ca in (-1/30, -1/6); s = flat(HBox; u2=f, ani=ca); o = flat(HBox; u2=f); HBox.step!(s, 200); HBox.step!(o, 200); d = zeros(32); w = zeros(32); near = zeros(0)
    for m in 1:554; HBox.step!(s, 1); HBox.step!(o, 1); d .+= (get_(s, 4) .- get_(o, 4))[3:34]; a0 = maximum(abs, get_(o, 1)[3:34]); w .+= [-1.5ca*(a0*k*sin(k*(q - 2.5)))^2 for q in 3:34]; push!(near, get_(s, 4)[19] - get_(o, 4)[19]); end
    w .-= sum(w)/32; d .-= sum(d)/32; r = sum(d .* w)/sum(w .* w); @printf("%s Ca %.4f: pressure across the shear %.4f of what it must be, rest %.1e of it; in the middle it swings from %.1e to %.1e; the wave's height against the one without: %.1e\n", abs(r - 1) < .03 ? "pass" : "FAIL", ca, r, sqrt(sum(abs2, d .- r .* w)/sum(abs2, w)), extrema(near)..., maximum(abs, get_(s, 1)[3:34])/maximum(abs, get_(o, 1)[3:34]) - 1); end
U = (.08, .03, .0); s = flat(HBox; u2=(x, z) -> (U..., 0.), ani=-1/6); HBox.step!(s, 200); e = maximum(abs(get_(s, d)[q] - U[d]) for d in 1:3, q in 3:34); println(e < 1e-12 ? "pass" : "FAIL", " uniform stream, largest departure ", e)
