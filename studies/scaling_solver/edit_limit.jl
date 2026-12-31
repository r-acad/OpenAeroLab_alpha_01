include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const D=joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav")
rep(joinpath(D,"linsolve_mg.jl"),"\"Largest coarsest line solved by an explicit Float64 inverse (decision P0a-3: about 700 cells).\"\nconst MG_COARSE_INVERSE_MAX = 700"=>
"\"\"\"Largest coarsest line solved by an explicit Float64 inverse. 700 cells until 23 Dec 2026 (decision P0a-3), which refused every C+H mesh refined twice\n(1,200 cells: Airfoil Lab's Fine) and thick bases; a hierarchy within the old limit is unchanged.\"\"\"\nconst MG_COARSE_INVERSE_MAX = 2048")
rep(joinpath(D,"mesh_remap.jl"),"<= MG_COARSE_INVERSE_MAX (700) at L0."=>"<= MG_COARSE_INVERSE_MAX on the mesh that is solved.")
