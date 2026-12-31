# Prototype (private): two-level preconditioner for the first-order block system.
#   smoother: alternating zebra line relaxation (linesolve.jl)
#   coarse correction: Galerkin agglomeration of fi x fj cells (piecewise-constant transfer, residuals summed),
#   which keeps the 5-point block structure including the wake cut; the coarse system is solved by sparse LU
#   (stand-in for further levels). Included into CMeshSolverKA after linesolve.jl.

mutable struct LabCoarse
    fi::Int;fj::Int;NI::Int;NJ::Int;NIW::Int;NIF::Int
    diagonal::Array{Float64,4};lower_i::Array{Float64,4};upper_i::Array{Float64,4}
    lower_j::Array{Float64,4};upper_j::Array{Float64,4}
    rc::Array{Float64,3};F
end
function lab_coarse_init(s::KSol;fi::Int=4,fj::Int=4)
    all(x->x%fi==0,(s.NI,s.NIW,s.NIF))&&s.NJ%fj==0||throw(ArgumentError("mesh not divisible by the agglomeration"))
    NI,NJ=s.NI÷fi,s.NJ÷fj;z()=zeros(4,4,NI,NJ)
    LabCoarse(fi,fj,NI,NJ,s.NIW÷fi,s.NIF÷fi,z(),z(),z(),z(),z(),zeros(4,NI,NJ),nothing)
end

function _lab_block_add!(dst,I,J,src,i,j)
    @inbounds for c in 1:16;dst[c+16*((I-1)+size(dst,3)*(J-1))]+=src[c+16*((i-1)+size(src,3)*(j-1))];end
end

"Galerkin coarse operator from the fine blocks, then its LU."
function lab_coarse_build!(C::LabCoarse,s::KSol,kw)
    fi,fj=C.fi,C.fj;NI,NJ,NIW,NIF=s.NI,s.NJ,s.NIW,s.NIF
    for a in (C.diagonal,C.lower_i,C.upper_i,C.lower_j,C.upper_j);fill!(a,0);end
    dg,li,ui,lj,uj=kw.diagonal,kw.lower_i,kw.upper_i,kw.lower_j,kw.upper_j
    Threads.@threads for J in 1:C.NJ
        for j in (J-1)*fj+1:J*fj,i in 1:NI
            I=(i-1)÷fi+1
            _lab_block_add!(C.diagonal,I,J,dg,i,j)
            if i>1;_lab_block_add!((i-2)÷fi+1==I ? C.diagonal : C.lower_i,I,J,li,i,j);end
            if i<NI;_lab_block_add!(i÷fi+1==I ? C.diagonal : C.upper_i,I,J,ui,i,j);end
            if j>1
                _lab_block_add!((j-2)÷fj+1==J ? C.diagonal : C.lower_j,I,J,lj,i,j)
            elseif i<=NIW||i>NIW+NIF
                _lab_block_add!(C.lower_j,I,J,lj,i,j)          # the cut partner's aggregate
            end
            if j<NJ;_lab_block_add!(j÷fj+1==J ? C.diagonal : C.upper_j,I,J,uj,i,j);end
        end
    end
    C.F=lu(lab_sparse(C,C.NI,C.NJ,C.NIW,C.NIF))
    C
end

"x += P * Ac^-1 * R * r  (r: tuple of fine residual fields)."
function lab_coarse_correct!(x,r,C::LabCoarse)
    fi,fj=C.fi,C.fj;rc=C.rc
    Threads.@threads for J in 1:C.NJ
        @inbounds for I in 1:C.NI,c in 1:4
            acc=0.0;rk=r[c]
            for j in (J-1)*fj+1:J*fj,i in (I-1)*fi+1:I*fi;acc+=rk[i,j];end
            rc[c,I,J]=acc
        end
    end
    e=reshape(C.F\vec(rc),4,C.NI,C.NJ)
    Threads.@threads for J in 1:C.NJ
        @inbounds for I in 1:C.NI,c in 1:4
            v=e[c,I,J];xk=x[c]
            for j in (J-1)*fj+1:J*fj,i in (I-1)*fi+1:I*fi;xk[i,j]+=v;end
        end
    end
    x
end

"x = P(b): pre-smooth, coarse correction, post-smooth (two-grid V(1,1) cycle from x = 0)."
function lab_twogrid_precond!(x,b,s::KSol,kw,L::LabLines,C::LabCoarse;pre::Int=1,post::Int=1)
    for k in 1:4;fill!(x[k],0);end
    for n in 1:pre;lab_line_smooth!(x,b,s,kw,L;zero_start=n==1);end
    if pre==0
        for k in 1:4;copyto!(L.r[k],b[k]);end
    else
        lab_block_residual!(L,b,x,s,kw)
    end
    lab_coarse_correct!(x,L.r,C)
    for _ in 1:post;lab_line_smooth!(x,b,s,kw,L);end
    x
end
