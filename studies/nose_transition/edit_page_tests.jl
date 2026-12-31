include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const T=joinpath(ARGS[1],"tools","tests")
rep(joinpath(T,"web_markup.jl"),"    @test options(\"lowspeed-march\")==[\"steady\",\"time\"]\n" => "    @test options(\"lowspeed-march\")==[\"steady\",\"time\"]\n    @test options(\"lowspeed-transition\")==[\"turbulent\",\"predicted\"]\n")
rep(joinpath(T,"fixtures","airfoil_workflow_dom.cjs"),
"'Low-speed sends no Ncrit; the history cadence travels once, at the top level');\n" => """'Low-speed sends no Ncrit; the history cadence travels once, at the top level');
  // The laminar layer up to the predicted transition: off by default; it brings Ncrit back, and a flap excludes it.
  ok(rebuilt.run.flow.lowspeed_transition===undefined&&\$('ncrit').closest('.field').classList.contains('hidden'),'The boundary layer is turbulent from the nose by default');
  \$('lowspeed-transition').value='predicted';rebuilt=build();
  ok(rebuilt.run.flow.lowspeed_transition==='predicted'&&rebuilt.run.flow.ncrit===9&&!\$('ncrit').closest('.field').classList.contains('hidden'),'The predicted transition is sent with its Ncrit');
  \$('gurney-enabled').checked=true;let refused='';try{build();}catch(error){refused=error.message;}
  ok(/cannot model a Gurney flap/.test(refused),'The predicted transition is refused with a Gurney flap');
  \$('gurney-enabled').checked=false;\$('lowspeed-transition').value='turbulent';
""")
