# Runs one test set of pbcav_steady_march.jl:   julia --project=pbcav/src/pbcav one_set.jl "<its name>"
s=replace(read(joinpath(@__DIR__,"pbcav_steady_march.jl"),String),"\r\n"=>"\n")
head=s[1:first(findfirst("@testset \"the steady mode\" begin",s))-1];i=first(findfirst("function blunt_case(",s));j=last(findnext("\nend\n",s,i))
k=first(findfirst("@testset \"$(ARGS[1])\" begin",s));l=last(findnext("\nend\n",s,k))
include_string(Main,replace(head,"@__DIR__"=>repr(@__DIR__))*s[i:j]*s[k:l],"one_set")
