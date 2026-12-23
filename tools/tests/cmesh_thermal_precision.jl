include(joinpath(@__DIR__,"cmesh_geometric_muscl.jl"))

@testset "Float64 thermal state, geometry, affine traces and uniform residual" begin
    s,mesh,met=rectangle_case(;scalar_type=Float64)
    @test eltype(s.rho)===eltype(s.Fi_r)===eltype(s.vol)===Float64
    @test typeof(s.eint)===typeof(s.uxi)===typeof(s.nu_lam)===Float64
    @test s.eint==.5*(3+s.drot)*(2/3)
    @test abs(sum(s.wa)-1)<2e-15
    coeff=affine_state!(s,mesh)
    w=M.set_airfoil_muscl_ka!(s,mesh.X,mesh.Y)
    M._airfoil_muscl_prepare!(s,w)
    @test eltype(w.states)===eltype(w.geometry.weights)===Float64
    errors=zeros(4)
    for j in 1:s.NJ,i in 1:s.NI,f in 1:4
        ii,jj=f==1 ? (i,j) : f==2 ? (i+1,j) : f==3 ? (i,j) : (i,j+1)
        fx=f<=2 ? (mesh.X[ii,j]+mesh.X[ii,j+1])/2 : (mesh.X[i,jj]+mesh.X[i+1,jj])/2
        fy=f<=2 ? (mesh.Y[ii,j]+mesh.Y[ii,j+1])/2 : (mesh.Y[i,jj]+mesh.Y[i+1,jj])/2
        for k in 1:4
            z,a,b=coeff[k];errors[k]=max(errors[k],abs(w.states[i,j,k,f]-(z+a*fx+b*fy)))
        end
    end
    @test maximum(errors)<2e-13
    M.set_freestream_ka!(s,.3,4.);s.wall_flux=false
    M.refresh_raw_residual_ka!(s;wallmode=Int32(0))
    errors64=[maximum(abs.(a)./s.vol) for a in (s.dc_r,s.dc_mx,s.dc_my,s.dc_e)]
    @test maximum(errors64)<1e-9
    @test all(isfinite,errors64)
    println("Float64 constant-state volume residual maxima: ",errors64)
    # Float32 metrics or rounded quadrature cannot masquerade as Float64 input.
    cx,cy,cz,qw,_,_=build_d3q39_static(Float64)
    met32=CMeshMetrics.build_metrics(mesh.X,mesh.Y,0,s.NI)
    @test_throws ArgumentError M.build_sol_ka(CPU(),met32;cxv=cx,cyv=cy,czv=cz,wv=qw,scalar_type=Float64)
    @test_throws ArgumentError M.build_sol_ka(CPU(),met;cxv=cx,cyv=cy,czv=cz,wv=Float32.(qw),scalar_type=Float64)
end

@testset "Float64 SST equations and prescribed omega constraints" begin
    s,mesh,_=rectangle_case(;scalar_type=Float64)
    s.wall_flux=true;s.nu_lam=hypot(s.uxi,s.uyi)/3e6
    M.set_sst_ka!(s);M.set_airfoil_muscl_ka!(s,mesh.X,mesh.Y)
    M.applyBC_ka!(s,Int32(2));M.prepare_dt_ka!(s,.45f0);M.sst_step_ka!(s)
    saved=map(copy,(s.tk,s.tom,s.nut,s.dtf));clock=s.last_global_dt
    d=M.steady_airfoil_diagnostics_ka(s)
    @test d.all_six_equation_residuals_available
    @test all(isfinite,(d.turb_k_equation_l2,d.turb_omega_equation_l2))
    @test d.turb_omega_wall_constraint_relative_linf<=1e-12
    @test d.turb_omega_wall_constraint_cells==2s.NIF
    @test all(isequal(a,b) for (a,b) in zip(saved,(s.tk,s.tom,s.nut,s.dtf)))
    @test s.last_global_dt==clock
end

@testset "Float64 kinetic block matrix" begin
    s,mesh,_=rectangle_case(;scalar_type=Float64)
    s.wall_flux=true;s.nu_lam=1e-5
    M.set_airfoil_muscl_ka!(s,mesh.X,mesh.Y;limiter=:venkat)
    w=M.build_airfoil_kinetic_block_workspace(s;fullvisc_block=true,block_scalar_type=Float64)
    @test eltype(w.diagonal)===eltype(w.face_i_left)===Float64
    @test eltype(M._airfoil_block4(w.diagonal,1,1))===Float64
    ql=M._airfoil_conserved4(1.,.2,.03,1.,s.eint,Float64)
    qr=M._airfoil_conserved4(.9,.15,.02,.95,s.eint,Float64)
    @test eltype(ql)===Float64
    a,b=M._airfoil_kinetic_face_jacobians(ql,qr,.06,.08,s.cxa,s.cya,s.cza,s.wa,s.drot,s.eint)
    @test eltype(a)===eltype(b)===Float64
    vl=SVector(.02,-.01,.015,.03);vr=SVector(-.01,.02,.01,-.02);h=1e-6
    reference=(M._airfoil_kinetic_flux2(ql+h*vl,qr+h*vr,.06,.08,s.cxa,s.cya,s.cza,s.wa,s.drot,s.eint)-
        M._airfoil_kinetic_flux2(ql-h*vl,qr-h*vr,.06,.08,s.cxa,s.cya,s.cza,s.wa,s.drot,s.eint))/(2h)
    @test norm(a*vl+b*vr-reference)<=3e-5*norm(reference)
    # the assembled matrix carries these blocks on its faces (convection alone: no viscosity)
    s.nu_lam=0.;M.applyBC_ka!(s,Int32(2));M._airfoil_kinetic_build!(s,w,fill(1.,s.NI,s.NJ))
    i,j=8,6;g=s.g;cell(ii,jj)=M._airfoil_conserved4(s.rho[ii+g,jj+g],s.ux[ii+g,jj+g],s.uy[ii+g,jj+g],s.T[ii+g,jj+g],s.eint,Float64)
    a,b=M._airfoil_kinetic_face_jacobians(cell(i-1,j),cell(i,j),s.Six[i,j],s.Siy[i,j],s.cxa,s.cya,s.cza,s.wa,s.drot,s.eint)
    @test isapprox(M._airfoil_block4(w.face_i_left,i,j),a;rtol=8eps(Float64))
    @test isapprox(M._airfoil_block4(w.face_i_right,i,j),b;rtol=8eps(Float64))
    @test_throws ArgumentError M.build_airfoil_kinetic_block_workspace(s;block_scalar_type=Float16)
end
