# edit_c24b_app.jl <repository>: the app part of the review's corrections of 24 Dec 2026 (sweeps start fresh with a predicted transition; fixed texts; the include order)
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
const A=joinpath(ARGS[1],"apps","airfoil_web"); const T=joinpath(ARGS[1],"tools","tests")
rep(joinpath(A,"src","lowspeed","lowspeed_backend.jl"),
"""    include(joinpath(@__DIR__, "..", "backends", "rans_convergence.jl"))
""" => """    include(joinpath(@__DIR__, "..", "backends", "rans_convergence.jl"))
include(joinpath(@__DIR__, "lowspeed_transition.jl"))
""",
"""initial flow: a neighbour's state costs it more steps than a fresh start."
function _lowspeed_start(""" => """initial flow: a neighbour's state costs it more steps than a fresh start. No trend with a predicted transition: its points move with the angle, and
where the layer turns turbulent k jumps by orders of magnitude between two angles, which no trend describes."
function _lowspeed_start(""",
"""    nothing, sweep === nothing || length(sweep.trend) < 2 ? String[]""" => """    nothing, sweep === nothing || length(sweep.trend) < 2 || get(ls, "transition", "turbulent") == "predicted" ? String[]""")
rep(joinpath(A,"src","backends","cfd_backend.jl"), """include(joinpath(@__DIR__,"..","lowspeed","lowspeed_transition.jl"))
""" => "")
rep(joinpath(A,"static","scripts","benchmarks.js"), "'lowspeed-resolution':'fine','lowspeed-tu':.1" => "'lowspeed-resolution':'fine','lowspeed-transition':'turbulent','lowspeed-tu':.1")
rep(joinpath(A,"static","scripts","app.js"), """incompressible and fully turbulent.` : "",""" => """incompressible and \${cfdRows.some(r=>r.diagnostics?.laminar_nose)?"laminar up to the predicted transition":"fully turbulent"}.` : "",""")
rep(joinpath(A,"static","index.html"), "pressure-based solver with fully turbulent SST in free air." => "pressure-based solver with the SST turbulence model in free air, turbulent from the nose unless Boundary layer says otherwise.")
rep(joinpath(A,"src","references","reference_data.jl"), "The pressure solver is incompressible and fully turbulent: Mach" => "The pressure solver is incompressible and, unless a laminar part is chosen, fully turbulent: Mach")
rep(joinpath(A,"README.md"), """solution the next two start fresh. The loads""" => """solution the next two start fresh. With **Laminar up to predicted transition**
every angle starts fresh, because the laminar part ends at another point at
each angle. The loads""")
rep(joinpath(T,"lowspeed_transition.jl"), """@testset "one point" begin
""" => """@testset "a sweep" begin                                                               # no trend: k jumps where the transition point passes
    sweep = (trend=["one", "two"],); start(; kw...) = B._lowspeed_start(B.lowspeed_configuration(flow(; kw...)), nothing, false, sweep)
    @test start() == (nothing, ["one/state_checkpoint.jls", "two/state_checkpoint.jls"]) && start(lowspeed_transition="predicted") == (nothing, String[])
end

@testset "one point" begin
""")
rep(joinpath(T,"fixtures","airfoil_workflow_dom.cjs"), "&&applied.flow.lowspeed_wall_cap_s===7200,'Stall preset selects NACA 0012, its sweep and its step and time limits');" =>
"&&applied.flow.lowspeed_wall_cap_s===7200&&\$('lowspeed-transition').value==='turbulent','Stall preset selects NACA 0012, its sweep, its step and time limits and a turbulent layer');")
