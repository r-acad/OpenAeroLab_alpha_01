# Prototype (private): mesh sequencing for the C-mesh airfoil. A coarse level keeps every f-th node of the
# fine mesh (NI, NJ, NIW, NIF must be divisible by f); a converged coarse state is interpolated to the next
# finer level as its initial guess. Host code (runs once per level).

function lab_coarsen_nodes(nodes,f::Int)
    f==1&&return nodes
    all(x->x%f==0,(nodes.NI,nodes.NJ,nodes.NIW,nodes.NIF))||throw(ArgumentError("mesh not divisible by $f"))
    (X=nodes.X[1:f:end,1:f:end],Y=nodes.Y[1:f:end,1:f:end],NIW=nodes.NIW÷f,NIF=nodes.NIF÷f,NI=nodes.NI÷f,NJ=nodes.NJ÷f)
end

"Interpolate the coarse solver's state (level spacing ratio f) onto the fine solver; both on the CPU."
function lab_prolong!(sf,sc,f::Int)
    NIc,NJc,NIWc,NIFc,gc=sc.NI,sc.NJ,sc.NIW,sc.NIF,sc.g
    NI,NJ,NIW,NIF,g=sf.NI,sf.NJ,sf.NIW,sf.NIF,sf.g
    (NI,NJ)==(f*NIc,f*NJc)||throw(ArgumentError("levels do not nest"))
    wall(I)=NIWc<I<=NIWc+NIFc
    dc=Array(sc.wdist);df=Array(sf.wdist)
    for (name,mode) in ((:rho,:lin),(:ux,:vel),(:uy,:vel),(:T,:lin),(:tk,:logk),(:tom,:logw),(:nut,:lognut))
        C=Array(getproperty(sc,name));F=Array(getproperty(sf,name))
        logmode=mode in (:logk,:logw,:lognut)
        tiny=1e-30
        # padded coarse array, index offsets +1: P[I+1,J+1] for I=0..NIc+1, J=0..NJc+1
        P=zeros(NIc+2,NJc+2)
        val(I,J)=(v=Float64(C[I+gc,J+gc]);logmode ? log(max(v,tiny)) : v)
        for J in 1:NJc,I in 1:NIc;P[I+1,J+1]=val(I,J);end
        for I in 1:NIc
            P[I+1,NJc+2]=P[I+1,NJc+1]
            P[I+1,1]=wall(I) ? P[I+1,2] : val(NIc+1-I,1)       # wake: the cut partner; wall: handled below
        end
        P[1,:].=P[2,:];P[end,:].=P[end-1,:]
        for j in 1:NJ,i in 1:NI
            xi=(i-0.5)/f+0.5;eta=(j-0.5)/f+0.5
            I0=clamp(floor(Int,xi),0,NIc);tx=xi-I0;J0=clamp(floor(Int,eta),0,NJc);ty=eta-J0
            v=(1-tx)*(1-ty)*P[I0+1,J0+1]+tx*(1-ty)*P[I0+2,J0+1]+(1-tx)*ty*P[I0+1,J0+2]+tx*ty*P[I0+2,J0+2]
            if J0==0&&NIW<i<=NIW+NIF
                # Below the first coarse cell centre on the foil: sublayer scaling with the wall distance.
                Ic=clamp(round(Int,xi),NIWc+1,NIWc+NIFc)
                q=clamp(Float64(df[i,j])/max(Float64(dc[Ic,1]),1e-30),0.0,1.0)
                row=(1-tx)*P[I0+1,2]+tx*P[I0+2,2]
                v=mode===:vel ? row*q : mode===:logw ? row-2log(max(q,1e-6)) : mode===:logk ? row+2log(max(q,1e-6)) :
                  mode===:lognut ? row+4log(max(q,1e-6)) : row
            end
            F[i+g,j+g]=logmode ? exp(v) : v
        end
        copyto!(getproperty(sf,name),F)
    end
    applyBC_ka!(sf,Int32(2));_lab_sst_bc!(sf)
    sf
end
