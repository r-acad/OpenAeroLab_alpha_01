using Test
const ROOT=normpath(joinpath(@__DIR__,"../.."))
@testset "Workbench HTML controls have unique IDs" begin
    for relative in ("apps/airfoil_web/static/index.html","apps/ludwig_web/static/index.html",
                     "apps/ludwig_web/static/aero_lab.html","apps/ludwig_web/static/solver_catalog.html")
        html=read(joinpath(ROOT,relative),String)
        ids=[m.captures[1] for m in eachmatch(r"\bid\s*=\s*\"([^\"]+)\"",html)]
        counts=Dict(id=>count(==(id),ids) for id in unique(ids))
        duplicates=sort!([id for (id,n) in counts if n>1])
        @testset "$relative" begin
            @test !isempty(ids)
            @test isempty(duplicates)
        end
    end
end

@testset "Airfoil setup defaults and control registry" begin
    html=read(joinpath(ROOT,"apps/airfoil_web/static/index.html"),String)
    script=read(joinpath(ROOT,"apps/airfoil_web/static/scripts/app.js"),String)
    function selected_value(id)
        select=match(Regex("(?s)<select\\b[^>]*\\bid=\""*id*"\"[^>]*>(.*?)</select>"),html)
        select===nothing && return nothing
        option=match(r"<option\b(?=[^>]*\bselected\b)[^>]*\bvalue=\"([^\"]+)\"[^>]*>",select.captures[1])
        option===nothing ? nothing : option.captures[1]
    end
    # The page opens on a section that can be run at once; a file is one of the other sources.
    @test selected_value("source-kind")=="naca4"
    @test selected_value("backend")=="lowspeed"
    @test selected_value("lowspeed-resolution")=="auto"
    registry=match(r"(?s)const el = Object.fromEntries\(\[(.*?)\]\.map",script)
    @test registry!==nothing
    ids=Set(m.captures[1] for m in eachmatch(r"\bid\s*=\s*\"([^\"]+)\"",html))
    registered=[m.captures[1] for m in eachmatch(r"\"([^\"]+)\"",registry.captures[1])]
    @test isempty(setdiff(registered,ids))
    @test length(registered)==length(unique(registered))
    @test "cancel-button" in ids
    server=read(joinpath(ROOT,"apps/airfoil_web/src/server.jl"),String)
    service_revision=parse(Int,match(r"\"api_revision\"\s*=>\s*(\d+)",server).captures[1])
    client_revision=parse(Int,match(r"const minimumServiceRevision\s*=\s*(\d+)",script).captures[1])
    @test service_revision>=29
    @test client_revision==service_revision
end

const PAGES=("apps/ludwig_web/static/index.html","apps/ludwig_web/static/solver_catalog.html",
             "apps/ludwig_web/static/aero_lab.html","apps/airfoil_web/static/index.html")

@testset "Every page carries the same header, and every link in it leads somewhere" begin
    link(m)=(m.captures[1],replace(m.captures[2],r"<[^>]*>"=>""))
    bars=map(PAGES) do page
        html=read(joinpath(ROOT,page),String)
        nav=match(r"(?s)<nav\b[^>]*app-nav[^>]*>(.*?)</nav>",html)
        @test nav!==nothing
        @test occursin("header-tools",html)                  # where search, help and theme stand
        @test occursin("/common-static/workbench.css",html) && occursin("/common-static/workbench.js",html)
        [link(m) for m in eachmatch(r"(?s)<a\b[^>]*href=\"([^\"]+)\"[^>]*>(.*?)</a>",nav.captures[1])]
    end
    @test all(==(first(bars)),bars)
    @test [last(entry) for entry in first(bars)]==["Airfoil Lab","Design search","Aero Lab","Solver guide"]
    @test first.(first(bars))==["/airfoil-lab","/airfoil-lab#design","/aero-lab","/solvers"]
    # A link to a place inside a page needs that place, or a script that reads it.
    guide=read(joinpath(ROOT,"apps/ludwig_web/static/solver_catalog.html"),String)
    ids=Set(m.captures[1] for m in eachmatch(r"\bid\s*=\s*\"([^\"]+)\"",guide))
    @test isempty(setdiff([m.captures[1] for m in eachmatch(r"href=\"#([^\"]+)\"",guide)],ids))
end

@testset "Airfoil workflow: solver first, sections in working order, Advanced groups, no withdrawn inputs" begin
    html=read(joinpath(ROOT,"apps/airfoil_web/static/index.html"),String)
    aside=match(r"(?s)<aside\b[^>]*setup-column[^>]*>(.*?)</aside>",html)
    @test aside!==nothing
    setup=aside.captures[1]
    options(id)=[m.captures[1] for m in eachmatch(r"<option\b[^>]*\bvalue=\"([^\"]*)\"",
        match(Regex("(?s)<select\\b[^>]*\\bid=\""*id*"\"[^>]*>(.*?)</select>"),html).captures[1])]
    # The solver decides which inputs exist: its selector stands above every step panel and offers runnable solvers only.
    solver=findfirst("id=\"backend\"",setup);first_panel=findfirst("data-airfoil-panel=",setup)
    @test solver!==nothing && first_panel!==nothing && first(solver)<first(first_panel)
    @test occursin(r"<span>Solver</span>\s*<select id=\"backend\"",setup)
    @test options("backend")==["lowspeed","transonic","cavitation","lbm","jxfoil","xfoil","both","cfd_both","xfoil_cfd_both","xfoil_lowspeed"]
    @test !occursin("disabled",match(r"(?s)<select id=\"backend\">(.*?)</select>",setup).captures[1])
    # The set-up is one column of sections in working order. The two that every run needs are open.
    details=[m.match for m in eachmatch(r"<details\b[^>]*>",setup)]
    sections=filter(d->occursin("setup-section",d),details)
    @test [match(r"data-airfoil-panel=\"([^\"]+)\"",d).captures[1] for d in sections]==["model","flow","mesh","solver","outputs"]
    @test [occursin(r"\sopen\b",d) for d in sections]==[true,true,false,false,false]
    # One Advanced group per section that has rarely needed settings, closed in the page source; no other disclosure widget.
    advanced=filter(d->occursin("advanced-group",d),details)
    @test length(sections)+length(advanced)==length(details)
    @test [match(r"id=\"([^\"]+)\"",d).captures[1] for d in advanced]==["advanced-flow","advanced-mesh","advanced-solver","advanced-outputs"]
    @test !any(d->occursin(r"\sopen\b",d),advanced)
    # One button to make the mesh and one to run, each once; Run and Cancel stand below the column, always in view.
    ids=[m.captures[1] for m in eachmatch(r"\bid\s*=\s*\"([^\"]+)\"",html)]
    @test all(id->count(==(id),ids)==1,("create-mesh","run-button","cancel-button","study-result-location"))
    @test isempty(intersect(ids,["create-mesh-step","run-step-button","menu-results"]))
    @test first(findlast("</details>",setup))<first(findfirst("id=\"run-button\"",setup))
    # Every view tab has its pane.
    @test [m.captures[1] for m in eachmatch(r"data-tab-target=\"([^\"]+)\"",html)]==[m.captures[1] for m in eachmatch(r"data-tab-panel=\"([^\"]+)\"",html)]
    # One mesh resolution control; removed controls are absent.
    @test count(==("preview-resolution"),ids)==1
    @test isempty(intersect(ids,["cfd-resolution","refine-mesh","open-saved-airfoil","transport","lbm-wall-model",
                                 "tab-button-campaign","tab-campaign","setup-method"]))
    # Removed options have no control: mesh profile, trailing-edge topology, base faces, low-speed topology, the
    # research implicit settings and the saved-setting list.
    @test isempty(intersect(ids,["cfd-mesh","gas-mesh-field","cfd-te-topology","cfd-te-topology-field","cfd-n-base","base-faces-field",
        "lowspeed-topology","implicit-method-options","saved-flow-overrides","clear-saved-flow-overrides","research-settings-note"]))
    @test !any(startswith("implicit-"),ids)
    @test options("rans-method")==["standard","newton"]
    @test options("lowspeed-resolution")==["auto","fine"]
    @test [m.captures[1] for m in eachmatch(r"data-validation=\"([^\"]+)\"",html)]==["rae2822-case9","oat15a-2.5","naca0012-stall"]
    @test !occursin("data-open-tab",html) && !occursin("data-command",html) && !occursin("research_settings",html)
    @test !occursin(r"(?i)a-plus|aplus",html)
    @test options("lowspeed-march")==["steady","time"]
    @test options("lowspeed-transition")==["predicted","turbulent"]
    @test isempty(intersect(ids,["lowspeed-start","lowspeed-mut-base","rans-acceleration","rans-acceleration-line","rans-acceleration-note"]))
    @test options("gurney-refine")==["auto","standard","fine"]
    @test !occursin(r"(?i)>[^<>]*legacy[^<>]*<",html)
    @test !occursin("campaign",html)
    # The server serves exactly the page files that exist, each under its own path only.
    server=read(joinpath(ROOT,"apps/airfoil_web/src/server.jl"),String)
    served=match(r"(?s)const STATIC_FILES = Dict\((.*?)\n\)",server)
    @test served!==nothing
    files=unique(m.captures[1] for m in eachmatch(r"=>\s*\"([^\"]+)\"",served.captures[1]))
    @test !isempty(files) && all(file->isfile(joinpath(ROOT,"apps/airfoil_web/static",file)),files)
    @test [m.captures[1] for m in eachmatch(r"\"([^\"]+)\"\s*=>",served.captures[1])]==files
    @test !occursin("campaign",server) && !occursin("research_settings",server)
    # The shared workbench script binds no hook that no page carries.
    workbench=read(joinpath(ROOT,"apps/common/static/workbench.js"),String)
    @test !occursin("data-open-tab",workbench) && !occursin("data-command",workbench)
end

@testset "Airfoil setup panel nesting" begin
    html=read(joinpath(ROOT,"apps/airfoil_web/static/index.html"),String)
    void=Set(["area","base","br","col","embed","hr","img","input","link","meta","param","source","track","wbr"])
    stack=String[];mismatches=String[]
    for tag in eachmatch(r"<(/?)([A-Za-z][\w:-]*)(?:[^>\"']|\"[^\"]*\"|'[^']*')*>",html)
        name=lowercase(tag.captures[2])
        name in void && continue
        endswith(tag.match,"/>") && continue
        if tag.captures[1]=="/"
            expected=isempty(stack) ? "none" : pop!(stack)
            name==expected || push!(mismatches,"expected /$expected, found /$name at $(tag.offset)")
        else
            push!(stack,name)
        end
    end
    @test isempty(mismatches)
    @test isempty(stack)
end
