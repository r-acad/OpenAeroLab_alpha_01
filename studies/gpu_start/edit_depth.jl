include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const R=ARGS[1]
rep(joinpath(R,"apps","airfoil_web","src","lowspeed_native_loader.jl"),
"_has_gpu()=Sys.which("=>"\"Windows makes no temporary file in a folder of more than 246 characters, and GPUCompiler writes its programs through one.\"\n_too_deep(depot)=Sys.iswindows() && length(joinpath(abspath(depot),\"scratchspaces\",\"0\"^36,\"disk_cache\",\"0\"^39))>246\n_has_gpu()=Sys.which(",
"function _load_gpu_variant(id::Base.PkgId,native_dir,depot)\n    push!(LOAD_PATH,GPU_CODE_ENV)\n"=>"function _load_gpu_variant(id::Base.PkgId,native_dir,depot)\n",
"    ready() && return Base.require(id),nothing\n    function plain"=>"    function plain",
"    note=joinpath(depot,\"gpu_code_failed.txt\")"=>"    _too_deep(depot) && return plain(\"the path of \"*depot*\" is too long for Windows\")\n    push!(LOAD_PATH,GPU_CODE_ENV)\n    ready() && return Base.require(id),nothing\n    note=joinpath(depot,\"gpu_code_failed.txt\")")
rep(joinpath(R,"tools","tests","lowspeed_gpu_code.jl"),
"tempdir(); prefix=\"gpu_code_test_\")"=>"tempdir(); prefix=\"g_\")          # short: Windows limits the path of the stored programs",
"env = [\"LUDWIG_PRIVATE_ROOT\" => joinpath(snap, \"private\")]"=>"env = [\"LUDWIG_PRIVATE_ROOT\" => mode == \"gpu\" ? TEMP : joinpath(snap, \"private\")]",
"walkdir(joinpath(snap, \"private\")); init=0)"=>"walkdir(joinpath(TEMP, \"TEMP_DELETEABLE\")); init=0)",
"        @test !any(r -> r.lock_left, values(runs))\n"=>"        @test !any(r -> r.lock_left, values(runs))\n        include(joinpath(APP, \"src\", \"lowspeed_native_loader.jl\"))\n        @test !AirfoilLowSpeedNative._too_deep(tempdir()) && AirfoilLowSpeedNative._too_deep(joinpath(tempdir(), \"x\"^150)) == Sys.iswindows()\n")
