# Lines of different lengths, solved whole in shared memory, cut into interleaved parts, or one work item per line (Thomas).
#   split_bench.jl <repo> <private root with the compiled GPU variant> <gpu|cpu>
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"))   # the shared lock, whatever the private root
ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src");include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"))
using Printf,Random,KernelAbstractions
const GPU=ARGS[3]=="gpu";const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=GPU);const P=L_.native;GPU && @eval using CUDA
const BE=GPU ? CUDABackend() : CPU();wait_()=KernelAbstractions.synchronize(BE)
isdefined(P,:_k_line_pcr_split!) || Base.include(P,joinpath(@__DIR__,"split_kernel.jl"))
function case(len,nl;uneven=false)
    rng=MersenneTwister(len+nl);n=uneven ? [rand(rng,1:len) for _ in 1:nl] : fill(len,nl);n[1]=len;ptr=Int32.(cumsum([1;n]));N=Int(ptr[end]-1);cell=Int32.(randperm(rng,N));uneven || (cell=Int32.(1:N))
    ta=-rand(rng,N);tc=-rand(rng,N);for l in 1:nl;ta[ptr[l]]=0;tc[ptr[l+1]-1]=0;end;td=-(ta.+tc).*(1 .+1e-6rand(rng,N)).+1e-9;r=randn(rng,N)
    den=similar(td);cp=similar(td);for l in 1:nl;c=0.0;for q in ptr[l]:ptr[l+1]-1;den[q]=td[q]-ta[q]*c;c=tc[q]/den[q];cp[q]=c;end;end
    d(a)=P._dev(BE,a);D=(set=d(Int32.(1:nl)),ptr=d(ptr),cell=d(cell),ta=d(ta),td=d(td),tc=d(tc),den=d(den),cp=d(cp),r=d(r));x=d(zeros(N));z=d(zeros(N))
    thomas()=P._launch!(P._k_line_thomas!,BE,nl,x,z,D.r,D.set,D.ptr,D.cell,D.ta,D.den,D.cp,Int32(1))
    whole(NM)=(W=min(NM,256);P._launch_wg!(P._k_line_pcr!,BE,nl*W,W,x,z,D.r,D.set,D.ptr,D.cell,D.ta,D.td,D.tc,Int32(1),Val(NM),Val(NM÷W),Val(trailing_zeros(NM))))
    parts(NM,K)=(W=min(NM,256);P._launch_wg!(P._k_line_pcr_split!,BE,(nl<<K)*W,W,x,z,D.r,D.set,D.ptr,D.cell,D.ta,D.td,D.tc,Int32(1),Val(NM),Val(NM÷W),Val(trailing_zeros(NM)),Val(K)))
    ms(f)=(for _ in 1:3;f();end;wait_();b=Inf;for _ in 1:3;t=time_ns();m=GPU ? 60 : 3;for _ in 1:m;f();end;wait_();b=min(b,(time_ns()-t)/1e6/m);end;b)
    thomas();wait_();ref=Array(x);res(v)=(m=0.0;for l in 1:nl,q in ptr[l]:ptr[l+1]-1;s=td[q]*v[cell[q]]-r[cell[q]];q>ptr[l] && (s+=ta[q]*v[cell[q-1]]);q<ptr[l+1]-1 && (s+=tc[q]*v[cell[q+1]]);m=max(m,abs(s));end;m/maximum(abs,r))
    out=[(@sprintf("Thomas %.3f ms",ms(thomas)),res(ref))]
    len<=1024 && (f=()->whole(max(32,nextpow(2,len)));t=ms(f);push!(out,(@sprintf("whole %.3f",t),res(Array(x)))))
    for K in 1:3;NM=max(32,nextpow(2,cld(len,1<<K)));(NM>1024 || NM<(GPU ? 128 : 32)) && continue;f=()->parts(NM,K);t=ms(f);push!(out,(@sprintf("%d parts of %d: %.3f",1<<K,NM,t),res(Array(x))));end
    println(nl," lines of ",uneven ? "1 to " : "",len,": ",join((@sprintf("%s (residual %.0e)",a,b) for (a,b) in out),", "));flush(stdout)
end
function all_()
    if GPU;for (len,nl) in ((192,768),(384,384),(768,48),(768,96),(1024,72),(1536,48),(1536,96),(2048,72),(3072,96),(3072,192));case(len,nl);end;end
    case(1500,60;uneven=true);case(3500,40;uneven=true);case(700,60;uneven=true);case(37,20;uneven=true)
end
if GPU
    H=AirfoilLowSpeedNative.take_lock!(L_,"line solver bench");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("line solver bench"));Base.invokelatest(all_);finally;AirfoilGPULock.release!(H);end
else;Base.invokelatest(all_);end
