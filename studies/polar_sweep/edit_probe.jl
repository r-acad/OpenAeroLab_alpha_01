include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
rep("polar_probe.jl",
"        a1=S[alpha-DA];a2=get(S,alpha-2DA,nothing);line=start===:line && a2!==nothing
        for f in P.STATE_FIELDS
            x=a1[f];line && (x=f in (:rk,:rw,:mut) && all(>(0),a1[f]) && all(>(0),a2[f]) ? a1[f].^2 ./ a2[f] : 2 .* a1[f] .- a2[f]);copyto!(getfield(st,f),x)
        end
        G=line ? 2a1[:G]-a2[:G] : a1[:G];"=>"        c=start in (:line,:linek) ? (2.0,-1.0) : start===:quad ? (3.0,-3.0,1.0) : (1.0,);A=[S[alpha-n*DA] for n in eachindex(c)]      # equal steps
        for f in P.STATE_FIELDS
            lg=f in (:rk,:rw,:mut) && all(a->all(>(0),a[f]),A)
            x=start===:linek && f in (:rk,:rw,:mut) ? A[1][f] : lg ? exp.(sum(c[n] .* log.(A[n][f]) for n in eachindex(c))) : sum(c[n] .* A[n][f] for n in eachindex(c));copyto!(getfield(st,f),x)
        end
        G=sum(c[n]*A[n][:G] for n in eachindex(c));",
"    note(@sprintf(\"alpha"=>"    mark(g,x)=something(findfirst(h->g(h)<x,r.hist),0)
    note(\"      steps to a flow residual of 1, 1e-1 .. 1e-6: \"*join((mark(h->h.steady,10.0^-i) for i in 0:6),' ')*\"; k and omega 1e-2 .. 1e-7: \"*join((mark(h->max(h.steady_k,h.steady_w),10.0^-i) for i in 2:7),' ')*\"; accelerated \$(r.steady.accelerated), limiter \$(r.steady.limiter_steps), first k, omega \$(round(r.hist[1].steady_k;sigdigits=2)) \$(round(r.hist[1].steady_w;sigdigits=2))\")
    note(@sprintf(\"alpha",
"(a==0 || (s===:line && a<2DA)) ||"=>"a<DA*(s===:quad ? 3 : s in (:line,:linek) ? 2 : 1) ||")
