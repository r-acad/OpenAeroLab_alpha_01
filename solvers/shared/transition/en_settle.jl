# en_settle.jl : moving the e^N trips of a steady march only when the flow is at rest with them (30 Dec 2026, opt-in: EN_SETTLE=rest of drive_case.jl; third transfer round, R3).
# The rule of the low-speed solver (src/pbcav/transition.jl, settle_station!), in chords behind the nose for each side: the reading itself first, then the crossing of the straight line
# through the last two tries, and every other time between a station too far forward and one too far back the middle of the two, so that the search ends.
const EN_NEAR=2e-3; const EN_JUMP=5e-3; const EN_TRIES=20; const EN_XMAX=0.98        # a reading this near its trip is accepted; one that jumps between two trips this near each other as well
mutable struct EnStation; s::Float64; r::Float64; longest::Float64; a::Float64; b::Float64; ga::Float64; gb::Float64; oa::Float64; ob::Float64; tries::Int; end
EnStation(s,longest)=EnStation(s,s,longest,-Inf,Inf,0.0,0.0,0.0,0.0,0)
"After a settled flow: the way to this side's next trip, 0 when it stays. `other`: the other side's trip at this reading."
function en_settle!(q::EnStation,other::Real)
    gap=q.r-q.s;abs(gap)<=EN_NEAR&&return 0.0
    p,gp=gap>0 ? (q.a,q.ga) : (q.b,q.gb)
    gap>0 ? (q.a=q.s;q.ga=gap;q.oa=other) : (q.b=q.s;q.gb=gap;q.ob=other)
    if q.b-q.a<EN_JUMP
        abs(q.oa-q.ob)<=EN_NEAR&&return 0.0
        gap>0 ? (q.b=Inf) : (q.a=-Inf);q.longest=EN_JUMP
    end
    q.tries+=1;q.tries>EN_TRIES&&return 0.0
    if isfinite(q.a)&&isfinite(q.b)
        x=iseven(q.tries) ? 0.5*(q.a+q.b) : q.a+(q.b-q.a)*q.ga/(q.ga-q.gb);e=0.1*(q.b-q.a);x=clamp(x,q.a+e,q.b-e)
    else
        x=q.r;isfinite(p)&&gap!=gp&&(z=q.s-gap*(q.s-p)/(gap-gp);(z-q.s)*gap>0&&(x=q.s+clamp((z-q.s)/gap,1.0,5.0)*gap))
    end
    x=clamp(q.s+clamp(x-q.s,-q.longest,q.longest),0.0,EN_XMAX);q.longest*=2
    way=abs(x-q.s);q.s=x;way
end
if abspath(PROGRAM_FILE)==@__FILE__                                                   # checks: a reading that answers its own trip, a jump, and that every search ends
    for (name,read_,want) in (("answers late",s->0.6-0.5*(s-0.6),0.6),("answers strongly",s->0.6-1.6*(s-0.6),0.6),("follows",s->0.3+0.7*(s-0.3),0.3),("jumps",s->s<0.45 ? 0.52 : 0.38,0.45))
        q=EnStation(0.5,Inf);n=0;while true;q.r=read_(q.s);n+=1;en_settle!(q,0.4)==0&&break;end
        ok=abs(q.s-want)<=EN_JUMP&&n<=EN_TRIES;println(ok ? "ok   " : "FAIL ",name,": trip ",round(q.s;digits=5)," after ",n," readings");ok||exit(1)
    end
end
