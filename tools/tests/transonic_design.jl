# The transonic tools on a small mesh, each a program of its own: a march to a steady flow with the default face flux (the app's), the exact matrix of
# that flow against differences, and two steps of the design tool, which must lower the drag by about what its exact derivatives promise, at the same lift.
# The march with a slowly raised angle runs with the older flux, named: that path must stay as it was.
using Test, TOML
const ROOT = normpath(joinpath(@__DIR__, "..", "..")); const HERE = joinpath(ROOT, "solvers", "transonic"); const WORK = mktempdir()
program(file, args...; env...) = (log = joinpath(WORK, basename(file) * ".log"); names = [string(k) => v for (k, v) in env]; cmd = `$(Base.julia_cmd()[1]) --startup-file=no --threads=$(Threads.nthreads()) --project=$(joinpath(ROOT, "src")) $(joinpath(HERE, file)) $args`;
    ok = success(run(pipeline(ignorestatus(addenv(cmd, "TRANSONIC_RESULTS" => joinpath(WORK, "results"), "TRANSONIC_DESIGNS" => joinpath(WORK, "designs"), "CUDA_VISIBLE_DEVICES" => "-1", names...)); stdout=log, stderr=log))); text = read(log, String);
    ok || println(last(text, 3000)); (ok, text))
number(text, re) = (m = match(re, text); m === nothing ? NaN : parse(Float64, m[1]))
job = joinpath(WORK, "results", "small")

@testset "the default flux, and what the user names instead" begin
    include(joinpath(HERE, "flux_default.jl")); N = "LUDWIG_KINETIC_" .* ["FLUX", "SHEAR_FLOOR", "SHEAR_FLOOR_LEVELS"]; seen(levels, set...) = withenv(() -> (flux_default!(levels); get.(Ref(ENV), N, nothing)), (n => nothing for n in N)..., set...)
    @test seen(3) == ["lowmach_shear", "0.15", "0.3,0.3,0.15"] && seen(1) == ["lowmach_shear", "0.15", nothing]
    @test seen(3, N[1] => "half_range") == ["", nothing, nothing] && seen(3, N[1] => "roe") == ["roe", nothing, nothing] && seen(2, N[2] => "0.4") == ["lowmach_shear", "0.4", "0.4,0.4"]
    M = (kinetic_flux_name=() -> "roe", _kinetic_shear_floor=() -> 0.3); @test flux_record(M) == Dict("flux" => "roe", "shear_floor" => 0.3)
    @test_logs (:warn, r"is not its solution") flux_compare(M, Dict("flux" => "lowmach_shear", "shear_floor" => 0.15), "a run"); @test_logs flux_compare(M, flux_record(M), "a run")
end

@testset "march to a steady flow" begin
    ok, text = program("drive_case.jl"; JOB_TAG="small", JOB_CASE="naca0012", JOB_MACH="0.5", JOB_ALPHA="2", JOB_NFOIL="192", JOB_NWAKE="32", JOB_NNORMAL="48", JOB_LEVELS="2,1", JOB_LOAD_TOLS="1e-5,1e-5", JOB_NSTEPS="200,200"); @test ok
    println(match(r"JOB DONE.*", text).match); @test isapprox(number(text, r"JOB DONE.*CL=([-\d.]+)"), 0.25212; atol=5e-4); @test isapprox(number(text, r"JOB DONE.*CD=([-\d.]+)"), 0.00844; atol=3e-5)
    s = TOML.parsefile(joinpath(job, "summary.toml"))["settings"]; @test s["flux"] == "lowmach_shear" && s["shear_floor"] == 0.15 && s["limiter"] == "venkat_chord"
    @test isfile(joinpath(job, "final_state.jls")) && isfile(joinpath(job, "surface.csv"))
end

@testset "the angle raised slowly ends in the same flow" begin
    small = (LUDWIG_KINETIC_FLUX="half_range", JOB_LIMITER="unlimited", JOB_CASE="naca0012", JOB_MACH="0.7", JOB_ALPHA="1", JOB_NFOIL="192", JOB_NWAKE="32", JOB_NNORMAL="48", JOB_LEVELS="2,1", JOB_LOAD_TOLS="1e-5,1e-5", JOB_NSTEPS="200,400")
    ok, text = program("drive_case.jl"; small..., JOB_TAG="ramp", JOB_MESH_ALPHA="2", JOB_ALPHA_RAMP="1.5:0.1,2:0.25", JOB_CL_START="20"); @test ok; println(match(r"JOB DONE.*", text).match)
    @test isapprox(number(text, r"JOB DONE.*CL=([-\d.]+)"), 0.31336; atol=5e-4); @test isapprox(number(text, r"JOB DONE.*CD=([-\d.]+)"), 0.01091; atol=3e-5); @test count("angle ramp", text) == 7
    c = TOML.parsefile(joinpath(WORK, "results", "ramp", "summary.toml"))["conditions"]; @test c["alpha_flow_deg"] == 2 && c["alpha_deg"] == 1 && c["mesh_alpha_deg"] == 2
    for bad in ((; JOB_ALPHA_RAMP="2:0.1", JOB_CL_TARGET="0.3"), (; JOB_ALPHA_RAMP="2:0"), (; JOB_ALPHA_RAMP="3:0.1,2:0.1")); @test !first(program("drive_case.jl"; small..., JOB_TAG="bad", bad...)); end
end

@testset "the exact matrix against differences" begin
    mkpath(joinpath(HERE, "exact", "work")); ok, text = program("exact/check_jacobian.jl", job, "1"); @test ok; e = [parse(Float64, m[1]) for m in eachmatch(r"\| all ([-\d.e]+)", text)]; println("relative errors: ", e); @test length(e) >= 3 && maximum(e) < 1e-5
end

@testset "two steps of the design tool" begin
    ok, text = program("design/optimize_airfoil.jl", job, "tag=try", "level=1", "cl=0.25", "mach=0.5", "iters=2", "method=sqp"); @test ok; println(match(r"END try.*", text).match)
    @test isapprox(number(text, r"END try.*at C_L ([-\d.]+)"), 0.25; atol=1e-7); @test -3 < number(text, r"END try.*change ([-+\d.]+) %") < -0.1
    ratios = [parse(Float64, m[1]) for m in eachmatch(r"predicted [-+\d.e]+, ratio ([-\d.]+)\), C_L", text)]; println("change of the drag over the one predicted: ", ratios); @test !isempty(ratios) && 0.7 < ratios[1] < 1.3
end
