# The workload leaves the module's four run switches as it found them.   restore.jl <gpu_precompile_workload.jl>
f=ARGS[1];s=read(f,String);i=first(findfirst("function _gpu_sst_workload()",s))
write(f,s[1:prevind(s,i)]*"""
"The two cases. The package is stored as this leaves it, so the module's run switches get their values back."
function _gpu_sst_workload()
    switches = (PBCav.PB_DOT, PBCav.PB_CPU_LAUNCH, PBCav.PB_SYNC, PBCav.PB_GRAPH); found = map(getindex, switches)
    attach_graphs!()
    try
        mktempdir() do dir
            redirect_stdout(devnull) do
                _gpu_case(GPU_SHARP, _gpu_section(joinpath(dir, "sharp.dat"), 0.0), mkdir(joinpath(dir, "sharp"))) +
                    _gpu_case(GPU_FLAP, _gpu_section(joinpath(dir, "blunt.dat"), 0.01), mkdir(joinpath(dir, "flap")))
            end
        end
    finally
        foreach(setindex!, switches, found)
    end
end
""")
