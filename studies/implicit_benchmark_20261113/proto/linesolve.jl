# Prototype (private): alternating zebra line relaxation on the assembled 5-point 4x4 block operator.
# Included into module CMeshSolverKA after flowlin.jl. KA kernels, one thread/GPU thread per grid line:
#   j-lines run wall-normal and continue through the wake cut (a wake pair is one line of 2*NJ cells);
#   i-lines run along the grid in the streamwise direction (the cut coupling of row 1 is lagged).
# Each colour is a block-Jacobi correction x += L^-1 (b - A x) over mutually independent lines, so the
# iteration converges to the exact inverse instead of an approximate factorisation.

struct LabLines{A,C}
    jdinv::A;jc::A;idinv::A;ic::A
    r::NTuple{4,C}
    jcolor::Vector{Int32};njcolor::Int;colcolor::Vector{Int32}
end

function lab_lines_init(s::KSol,kw)
    b4()=similar(kw.diagonal)
    NIF,NIW=s.NIF,s.NIW;nl=NIF+NIW
    # Greedy colouring of the j-lines: foil columns l=1..NIF, wake pairs NIF+w.
    nb(l)=l<=NIF ? (l==1 ? (NIW>0 ? NIF+NIW : 0) : l-1, l==NIF ? (NIW>0 ? NIF+NIW : 0) : l+1) :
        (l-NIF>1 ? l-1 : 0, l-NIF<NIW ? l+1 : 0, l-NIF==NIW ? 1 : 0, l-NIF==NIW ? NIF : 0)
    color=fill(Int32(-1),nl)
    for l in 1:nl
        used=Set(color[n] for n in nb(l) if n>0)
        c=Int32(0);while c in used;c+=Int32(1);end
        color[l]=c
    end
    for l in 1:nl,n in nb(l);n>0&&color[n]==color[l]&&error("line colouring failed");end
    colcolor=Int32[i<=NIW ? color[NIF+i] : i>NIW+NIF ? color[NIF+s.NI+1-i] : color[i-NIW] for i in 1:s.NI]
    LabLines(b4(),b4(),b4(),b4(),ntuple(_->similar(s.dtf),4),color,Int(maximum(color))+1,colcolor)
end

@kernel function _k_lab_jline_factor!(dinv,cmat,@Const(lower),@Const(diagonal),@Const(upper),
    NI::Int32,NJ::Int32,NIW::Int32,NIF::Int32)
    l=@index(Global,Linear)
    @inbounds if l<=NIW+NIF
        B=eltype(diagonal);count=l<=NIF ? NJ : Int32(2)*NJ
        prev=zero(SMatrix{4,4,B,16})
        for m in Int32(1):count
            i,j,lo,hi=_airfoil_block_cut_cell(l,m,lower,upper,NI,NJ,NIW,NIF)
            di=inv(_airfoil_block4(diagonal,i,j)-lo*prev)
            ci=m<count ? di*hi : zero(SMatrix{4,4,B,16})
            _airfoil_block4_store!(dinv,di,i,j);_airfoil_block4_store!(cmat,ci,i,j)
            prev=ci
        end
    end
end

@kernel function _k_lab_iline_factor!(dinv,cmat,@Const(lower),@Const(diagonal),@Const(upper),NI::Int32,NJ::Int32)
    j=@index(Global,Linear)
    @inbounds if j<=NJ
        B=eltype(diagonal);prev=zero(SMatrix{4,4,B,16})
        for i in Int32(1):NI
            lo=i>1 ? _airfoil_block4(lower,i,j) : zero(SMatrix{4,4,B,16})
            di=inv(_airfoil_block4(diagonal,i,j)-lo*prev)
            ci=i<NI ? di*_airfoil_block4(upper,i,j) : zero(SMatrix{4,4,B,16})
            _airfoil_block4_store!(dinv,di,i,j);_airfoil_block4_store!(cmat,ci,i,j)
            prev=ci
        end
    end
end

function lab_lines_factor!(L::LabLines,s::KSol,kw)
    ni,nj,niw,nif=Int32(s.NI),Int32(s.NJ),Int32(s.NIW),Int32(s.NIF)
    _k_lab_jline_factor!(s.backend)(L.jdinv,L.jc,kw.lower_j,kw.diagonal,kw.upper_j,ni,nj,niw,nif;ndrange=s.NIW+s.NIF)
    _k_lab_iline_factor!(s.backend)(L.idinv,L.ic,kw.lower_i,kw.diagonal,kw.upper_i,ni,nj;ndrange=s.NJ)
    L
end

# r = b - A x
@kernel function _k_lab_residual!(r1,r2,r3,r4,@Const(b1),@Const(b2),@Const(b3),@Const(b4),
    @Const(x1),@Const(x2),@Const(x3),@Const(x4),
    @Const(li),@Const(ui),@Const(lj),@Const(dg),@Const(uj),NI::Int32,NJ::Int32,NIW::Int32,NIF::Int32,
    @Const(colcolor),mode::Int32,c::Int32)
    # mode 0: every cell; 1: only columns of j-line colour c; 2: only rows of parity c.
    i,j=@index(Global,NTuple)
    @inbounds if i<=NI&&j<=NJ&&(mode==Int32(0)||(mode==Int32(1)&&colcolor[i]==c)||(mode==Int32(2)&&(j&Int32(1))==c))
        B=eltype(dg);x=(x1,x2,x3,x4)
        acc=_airfoil_block4(dg,i,j)*_airfoil_vec4(x,i,j,B)
        if i>1;acc+=_airfoil_block4(li,i,j)*_airfoil_vec4(x,i-Int32(1),j,B);end
        if i<NI;acc+=_airfoil_block4(ui,i,j)*_airfoil_vec4(x,i+Int32(1),j,B);end
        if j>1
            acc+=_airfoil_block4(lj,i,j)*_airfoil_vec4(x,i,j-Int32(1),B)
        elseif i<=NIW||i>NIW+NIF
            acc+=_airfoil_block4(lj,i,j)*_airfoil_vec4(x,NI+Int32(1)-i,Int32(1),B)
        end
        if j<NJ;acc+=_airfoil_block4(uj,i,j)*_airfoil_vec4(x,i,j+Int32(1),B);end
        r1[i,j]=b1[i,j]-acc[1];r2[i,j]=b2[i,j]-acc[2];r3[i,j]=b3[i,j]-acc[3];r4[i,j]=b4[i,j]-acc[4]
    end
end

# x += L_j^-1 r on the j-lines of one colour.
@kernel function _k_lab_jline_solve!(x1,x2,x3,x4,r1,r2,r3,r4,@Const(dinv),@Const(cmat),
    @Const(lower),@Const(upper),@Const(color),c::Int32,NI::Int32,NJ::Int32,NIW::Int32,NIF::Int32)
    l=@index(Global,Linear)
    @inbounds if l<=NIW+NIF&&color[l]==c
        B=eltype(dinv);x=(x1,x2,x3,x4);r=(r1,r2,r3,r4)
        count=l<=NIF ? NJ : Int32(2)*NJ
        prev=zero(SVector{4,B})
        for m in Int32(1):count
            i,j,lo,_=_airfoil_block_cut_cell(l,m,lower,upper,NI,NJ,NIW,NIF)
            y=_airfoil_block4(dinv,i,j)*(_airfoil_vec4(r,i,j,B)-lo*prev)
            _airfoil_vec4_store!(r,y,i,j);prev=y
        end
        i,j,_,_=_airfoil_block_cut_cell(l,count,lower,upper,NI,NJ,NIW,NIF)
        next=_airfoil_vec4(r,i,j,B)
        x1[i,j]+=next[1];x2[i,j]+=next[2];x3[i,j]+=next[3];x4[i,j]+=next[4]
        for m in count-Int32(1):Int32(-1):Int32(1)
            i,j,_,_=_airfoil_block_cut_cell(l,m,lower,upper,NI,NJ,NIW,NIF)
            next=_airfoil_vec4(r,i,j,B)-_airfoil_block4(cmat,i,j)*next
            x1[i,j]+=next[1];x2[i,j]+=next[2];x3[i,j]+=next[3];x4[i,j]+=next[4]
        end
    end
end

# x += L_i^-1 r on the i-lines (rows) of one parity.
@kernel function _k_lab_iline_solve!(x1,x2,x3,x4,r1,r2,r3,r4,@Const(dinv),@Const(cmat),
    @Const(lower),c::Int32,NI::Int32,NJ::Int32)
    j=@index(Global,Linear)
    @inbounds if j<=NJ&&(j&Int32(1))==c
        B=eltype(dinv);r=(r1,r2,r3,r4)
        prev=zero(SVector{4,B})
        for i in Int32(1):NI
            y=i>1 ? _airfoil_block4(dinv,i,j)*(_airfoil_vec4(r,i,j,B)-_airfoil_block4(lower,i,j)*prev) :
                    _airfoil_block4(dinv,i,j)*_airfoil_vec4(r,i,j,B)
            _airfoil_vec4_store!(r,y,i,j);prev=y
        end
        next=_airfoil_vec4(r,NI,j,B)
        x1[NI,j]+=next[1];x2[NI,j]+=next[2];x3[NI,j]+=next[3];x4[NI,j]+=next[4]
        for i in NI-Int32(1):Int32(-1):Int32(1)
            next=_airfoil_vec4(r,i,j,B)-_airfoil_block4(cmat,i,j)*next
            x1[i,j]+=next[1];x2[i,j]+=next[2];x3[i,j]+=next[3];x4[i,j]+=next[4]
        end
    end
end

"x = P(b): `sweeps` alternating zebra line relaxations from x = 0. directions: :ji (both), :j or :i."
function lab_line_precond!(x,b,s::KSol,kw,L::LabLines;sweeps::Int=2,directions::Symbol=:ji)
    bk=s.backend;ni,nj,niw,nif=Int32(s.NI),Int32(s.NJ),Int32(s.NIW),Int32(s.NIF)
    for k in 1:4;fill!(x[k],0);end
    for n in 1:sweeps;lab_line_smooth!(x,b,s,kw,L;zero_start=n==1,directions);end
    x
end

"Full residual r = b - A x into L.r."
function lab_block_residual!(L::LabLines,b,x,s::KSol,kw;mode::Int=0,c::Int=0)
    _k_lab_residual!(s.backend)(L.r...,b...,x...,kw.lower_i,kw.upper_i,kw.lower_j,kw.diagonal,kw.upper_j,
        Int32(s.NI),Int32(s.NJ),Int32(s.NIW),Int32(s.NIF),L.colcolor,Int32(mode),Int32(c);ndrange=(s.NI,s.NJ))
    L.r
end

"One alternating zebra line sweep continuing from the current x. Each colour only needs the residual on its own lines."
function lab_line_smooth!(x,b,s::KSol,kw,L::LabLines;zero_start::Bool=false,directions::Symbol=:ji)
    bk=s.backend;ni,nj,niw,nif=Int32(s.NI),Int32(s.NJ),Int32(s.NIW),Int32(s.NIF)
    first=zero_start
    if directions!==:i
        for c in 0:L.njcolor-1
            if first
                for k in 1:4;copyto!(L.r[k],b[k]);end
            else
                lab_block_residual!(L,b,x,s,kw;mode=1,c)
            end
            first=false
            _k_lab_jline_solve!(bk)(x...,L.r...,L.jdinv,L.jc,kw.lower_j,kw.upper_j,L.jcolor,Int32(c),
                ni,nj,niw,nif;ndrange=s.NIW+s.NIF)
        end
    end
    if directions!==:j
        for c in 0:1
            if first
                for k in 1:4;copyto!(L.r[k],b[k]);end
            else
                lab_block_residual!(L,b,x,s,kw;mode=2,c)
            end
            first=false
            _k_lab_iline_solve!(bk)(x...,L.r...,L.idinv,L.ic,kw.lower_i,Int32(c),ni,nj;ndrange=s.NJ)
        end
    end
    x
end

# Field views of a flat vector ordered (i,j,component), so Krylov vectors need no copies.
lab_fields(v::AbstractVector,NI::Int,NJ::Int)=ntuple(k->reshape(view(v,(k-1)*NI*NJ+1:k*NI*NJ),NI,NJ),4)
