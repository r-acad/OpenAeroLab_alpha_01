# chord.jl [chord in m]: Reynolds number of the six conditions at a real chord. Speed from the cavitation number as Ng et al. (2025, eq. 3, table 2) define it: sea water 1025 kg/m3, 1.22e-3 kg/(m s),
# vapour pressure 3.3 kPa, 0.3 m deep. And JXfoil's change of lift at a fixed angle from the old Reynolds number to the new one, on the curve's six flapped sections, trips at 0.01 c.
using JXfoil,Printf,DelimitedFiles
const CH=length(ARGS)>0 ? parse(Float64,ARGS[1]) : .5;const SIG=[.52,.38,.33,.44,.33,.32];const RE=[3.5,5.,6.,4.,6.,8.]*1e6;const CL=[.50,.26,.19,.37,.18,.13];const A=[.808,-.241,-.267,.252,-.321,-.299]
const PINF=101325+1025*9.81*.3-3300;const NU=1.22e-3/1025
for k in 1:6;v=sqrt(PINF/(.5*1025*SIG[k]));@printf("condition %d: sigma %.2f, %.2f m/s = %.1f knots; the Re %.1fe6 used so far is a chord of %.3f m; at %.2f m Re %.2fe6 (x %.2f)\n",k,SIG[k],v,v/.514444,RE[k]/1e6,RE[k]*NU/v,CH,v*CH/NU/1e6,v*CH/NU/RE[k]);end
Threads.@threads for k in 1:6
    v=sqrt(PINF/(.5*1025*SIG[k]));P=readdlm("sections/c25bs/p$k.dat";skipstart=1);af=Airfoil("p$k",Float64.(P[:,1]),Float64.(P[:,2]))
    s="condition $k: ";try;q=[solve_coupled_case_viscal(af,A[k];reynolds=re,xtr_top=.01,xtr_bot=.01) for re in (RE[k],v*CH/NU)];s*=@sprintf("lift %.4f -> %.4f (%+.4f), drag %.5f -> %.5f, converged %s",q[1].cl,q[2].cl,q[2].cl-q[1].cl,q[1].cd,q[2].cd,[x.provenance.converged for x in q]);catch e;s*="failed: "*first(sprint(showerror,e),200);end;println(s)
end
