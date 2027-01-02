# card_solver_cases.jl : small cases with exact solutions for the three-dimensional card solver (src/main.jl)
#   julia card_solver_cases.jl make <folder>      writes <folder>/CASES/<name>/config.yaml and a marker body
#   then, from the repository's folder, for each name:   julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case <folder>/CASES/<name>
#   (on the processor set CUDA_VISIBLE_DEVICES=-1 first; without it the program takes the card)
#   julia card_solver_cases.jl read <folder> <output folder>      tables of what was computed
# Cases: wave_one_size, wave_default, wave_physical (decay of a shear wave; one cell size, two sizes with the default and with level_viscosity "physical"); plate (channel whose walls stop the flow at once: Stokes' first problem), plate_not_wrapped (the same without the setting that lets a box of one block repeat sideways)
using Printf
const V3 = NTuple{3,Float64}; const U = 0.08; const SPEED = 34.3        # speed in cells a step, in m/s (only ratios count)
function marker(path, hi::V3)                                            # a closed box from the origin; it only tells the program where to refine
    p = [(x, y, z) for (x, y, z) in ((0., 0., 0.), (hi[1], 0., 0.), (hi[1], hi[2], 0.), (0., hi[2], 0.), (0., 0., hi[3]), (hi[1], 0., hi[3]), hi, (0., hi[2], hi[3]))]
    T = [(p[q[1]], p[q[i]], p[q[i+1]]) for q in ((1, 4, 3, 2), (5, 6, 7, 8), (1, 2, 6, 5), (4, 8, 7, 3), (1, 5, 8, 4), (2, 3, 7, 6)) for i in 2:3]
    open(path, "w") do o; write(o, zeros(UInt8, 80), UInt32(length(T))); for (a, b, c) in T
        u = b .- a; w = c .- a; n = (u[2]*w[3] - u[3]*w[2], u[3]*w[1] - u[1]*w[3], u[1]*w[2] - u[2]*w[1]); n = n ./ sqrt(sum(abs2, n)); for v in (n, a, b, c), q in v; write(o, Float32(q)); end; write(o, UInt16(0)); end; end
end
function config(; title, cells, levels, nu, steps, dump, up, down, height, span, walls, wave, rule="", amr)
    start = wave ? "    type: \"gaussian_y\"\n    gaussian:\n      center_y: 0.5\n      sigma_y: 0.125\n      rho_amplitude: 0.0\n      ux_amplitude: 0.008" : "    type: \"uniform\""; onoff = wave ? "false" : "true"
    refine = levels > 1 ? "    strategy: \"geometry_first\"\n    margin: 1\n    margin_upstream: 1\n    margin_downstream: 1\n    margin_span: 1\n    margin_up: 1\n    margin_down: 1\n    span_uniform_levels: true\n    body_shell_blocks: 0\n    wake_enabled: false\n    quintic_bspline_prolongation: true\n    interface_cubic_temporal: true\n    interface_quintic_temporal: true\n" : ""
    isempty(rule) || (refine *= "    level_viscosity: \"$rule\"\n"); temporal = levels > 1 ? "    temporal_interpolation: true\n    interface_macro_temporal_interpolation: true\n" : ""
    """
# $title
basic:
  stl_file: ["marker.stl"]
  stl_scale: 1.0
  alpha: 0.0
  beta: 0.0
  surface_resolution: $cells
  num_levels: $levels
  reference_area_of_full_model: 1.0
  reference_chord: 1.0
  reference_length_for_meshing: 1.0
  reference_dimension: "x"
  minimum_facet_size: 0.0
  subdivision: false
  fluid:
    density: 1.0
    kinematic_viscosity: $nu
    speed_of_sound: 343.0
  flow:
    velocity: $SPEED
  simulation:
    steps: $steps
    ramp_steps: 0
    output_freq: $(steps + 1)
    slice_output_freq: $steps
    output_startup_slices: false
    output_startup_volume: false
    output_dir: "RESULTS"
    output_fields: {density: true, velocity: true, velocity_magnitude: true, pressure: true, mach: false, temperature: false, schlieren: false, wall_distance: false, obstacle: true, level: true, bouzidi: false}
advanced:
  solver_preset: "vanilla"
  initial_condition:
$start
    uniform:
      use_freestream_velocity: true
  numerics:
    lattice: "d3q27"
    compressible_mode: false
    compressibility_correction: false
    collision_operator: "cumulant"
    adaptive_omega_4: true
    limiter: "factored"
    u_lattice: $U
    c_wale: $(wave ? "0.0" : "0.5")
    tau_min: 0.501
    tau_safety_factor: 1.0
    inlet_turbulence_intensity: 0.0
    nu_sgs_background: 0.0
    sponge_blend_distributions: false
$temporal    recursive_regularization: {enabled: false, min_level: 1}
    variable_nu_sgs: {enabled: false}
    svv_yz: {enabled: $onoff, epsilon: 0.002, min_level: 1}
    svv_x: {enabled: $onoff, epsilon: 0.002, max_level: 6}
    hrr_hybridization: false
    hrr_sigma_per_level: [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
  thermal: {enabled: false}
  high_re:
    auto_levels: false
    min_coarse_blocks: 1
    wall_model: {enabled: false, type: "equilibrium", y_plus_target: 100.0}
  domain:
    upstream: $up
    downstream: $down
    lateral: 0.5
    height: $height
    span_override: $span
    sponge_thickness: 0.20
  refinement:
    block_size: 8
    symmetric_analysis: false
    marker_only: true
$refine  boundary:
    method: "bouzidi"
    bc_scheme: "grad"
    grad_velocity_mode: "q_blend"
    bouzidi_levels: 1
    use_float16_qmap: false
    q_min_threshold: 0.02
    ff_fallback: "wall_eq"
    missed_link_fix: "bounded_blend"
    q_geometry: "stl_ray"
    outlet_mode: "extrapolate"
    inlet_density: "local"
    periodic_y: true
$(amr ? "    periodic_y_amr: true\n" : "")    z_walls: "$walls"
    outlet_nscbc: {enabled: false}
  forces:
    enabled: false
    output_freq: $steps
  diagnostics:
    freq: $(min(steps, 400))
    stability_check: true
    print_tau_warning: true
    mass_conservation_diagnostics: false
    amr_interface_diagnostics: false
    amr_seam_all_steps: false
    raw_state_dump_freq: $dump
  slice: {mode: "production", cosmetic_filtering: false}
  gpu: {async_depth: 8}
"""; end
viscosity(nu, cells) = nu*SPEED/U/cells                                  # m^2/s from cells^2 a step at the finest cells
wave(; cells, levels, rule="") = config(; title="decay of a shear wave", cells, levels, rule, nu=viscosity(0.04*cells/32, cells), steps=800, dump=400, up=8.0, down=1.5, height=0.0, span=(cells - 0.5)/cells, walls="slip", wave=true, amr=true)
const CASES = ["wave_one_size" => (() -> wave(cells=32, levels=1), (.5, .01, .49)), "wave_default" => (() -> wave(cells=64, levels=2), (.5, .01, .49)), "wave_physical" => (() -> wave(cells=64, levels=2, rule="physical"), (.5, .01, .49)),
    "plate" => (() -> config(; title="Stokes' first problem at the walls of a channel", cells=64, levels=1, nu=viscosity(0.005, 64), steps=4800, dump=1200, up=1.0, down=14.98, height=1.865, span=0.1171875, walls="no_slip", wave=false, amr=true), (.01, .01, .01)),
    "plate_not_wrapped" => (() -> config(; title="the same without periodic_y_amr: the box is one block wide and does not repeat sideways", cells=64, levels=1, nu=viscosity(0.005, 64), steps=4800, dump=1200, up=1.0, down=14.98, height=1.865, span=0.1171875, walls="no_slip", wave=false, amr=false), (.01, .01, .01))]
"One level of a whole field written by the program: speed along the channel by place in the whole box, and the cell size."
function level(path); open(path) do o
    read(o, Int32) == Int32(0x4C424D31) || error("not a field file: ", path); l, n, b, gx, gy, gz = (Int(read(o, Int32)) for _ in 1:6); dx = read(o, Float64); c = Matrix{Int32}(undef, 3, n); read!(o, c); skip(o, 4*b^3*n); v = Array{Float32}(undef, b, b, b, n, 3); read!(o, v)
    F = fill(NaN32, gx*b, gy*b, gz*b); for q in 1:n; i, j, k = (c[:, q] .- 1) .* b; F[i+1:i+b, j+1:j+b, k+1:k+b] .= v[:, :, :, q, 1]; end; l, dx, F; end; end
field(folder, name, step) = (d = joinpath(folder, "CASES", name, "RESULTS", "raw_state", @sprintf("step_%06d", step)); [level(joinpath(d, f)) for f in sort(readdir(d)) if endswith(f, ".bin")])
mean(v) = sum(v)/length(v)
function erf(x); n = 400; h = x/n; 2/sqrt(pi)*h/3*(1 + exp(-x^2) + 4sum(exp(-((2i - 1)*h)^2) for i in 1:n÷2) + 2sum(exp(-(2i*h)^2) for i in 1:n÷2-1)); end
if ARGS[1] == "make"
    for (name, (c, box)) in CASES; d = joinpath(ARGS[2], "CASES", name); mkpath(d); write(joinpath(d, "config.yaml"), c()); marker(joinpath(d, "marker.stl"), box); println(d); end
else
    folder, out = ARGS[2], ARGS[3]; mkpath(out); done(name, step) = isdir(joinpath(folder, "CASES", name, "RESULTS", "raw_state", @sprintf("step_%06d", step)))
    open(joinpath(out, "wave_height.csv"), "w") do h; open(joinpath(out, "wave_viscosity.csv"), "w") do w      # largest sine part of the speed over the width, at each place along the channel
        println(h, "case,level,x,height_400,height_800"); println(w, "case,level,from_x,to_x,ratio")
        for name in first.(CASES)[1:3]; done(name, 800) || continue; A = field(folder, name, 400); B = field(folder, name, 800)
            for ((l, dx, a), (_, _, b)) in zip(A, B); ny = size(a, 2); k = 2pi/ny; S = Tuple{Float64,Float64,Float64}[]
                for i in axes(a, 1); K = [q for q in axes(a, 3) if !any(isnan, view(a, i, :, q))]; isempty(K) && continue; high(F) = mean(abs(sum(F[i, j, q]*cis(-k*(j - .5)) for j in 1:ny))*2/ny for q in K); push!(S, ((i - .5)*dx, high(a), high(b))); @printf(h, "%s,%d,%.5f,%.6e,%.6e\n", name, l, S[end]...); end
                nu = 0.04*(1/32/dx); steps = 400*(1/32/dx); for (x0, x1) in (l == 1 ? ((4., 6.),) : ((8.1, 8.4),)); R = [s for s in S if x0 <= s[1] <= x1]; isempty(R) && continue; @printf(w, "%s,%d,%g,%g,%.5f\n", name, l, x0, x1, log(sum(r[2] for r in R)/sum(r[3] for r in R))/(k^2*steps)/nu); end
            end; end; end; end
    for name in ("plate", "plate_not_wrapped"); done(name, 4800) && open(joinpath(out, name*"_profiles.csv"), "w") do p; open(joinpath(out, name*"_thickness.csv"), "w") do t
        println(p, "step,x,distance,stretched,exact,lower,upper"); println(t, "step,x,core,exact_thickness,lower,upper,first_cell_exact,first_cell_lower,first_cell_upper,largest_profile_error")
        for (step, xs) in ((2400, (401, 501, 601, 701, 801)), (4800, (601, 701, 801))); _, _, F = field(folder, name, step)[1]; nz = size(F, 3); m = nz ÷ 2; s = 2sqrt(0.005*step)
            for i in xs; u = [mean(view(F, i, :, k)) for k in 1:nz]; c = (u[m] + u[m+1])/2; e = [erf((k - .5)/s) for k in 1:m]; lo = u[1:m] ./ c; hi = reverse(u[m+1:nz]) ./ c; K = 1:min(m, ceil(Int, 3s))
                @printf(t, "%d,%.1f,%.5f,%.4f,%.4f,%.4f,%.5f,%.5f,%.5f,%.5f\n", step, i - .5, c/U, s/sqrt(pi), sum(1 .- lo), sum(1 .- hi), e[1], lo[1], hi[1], maximum(max(abs(lo[k] - e[k]), abs(hi[k] - e[k])) for k in K))
                for k in K; @printf(p, "%d,%.1f,%.1f,%.5f,%.6f,%.6f,%.6f\n", step, i - .5, k - .5, (k - .5)/s, e[k], lo[k], hi[k]); end; end; end; end; end; end
    foreach(f -> println(f, "\n", read(joinpath(out, f), String)), filter(f -> occursin("viscosity", f) || occursin("thickness", f), readdir(out)))
end
