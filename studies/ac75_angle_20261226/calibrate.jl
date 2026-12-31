# calibrate.jl: the model against the solver's stored runs of iteration 62: NACA-type check of the panel method, the lift law, the correction at the required lift, and what it then predicts at the other angles
include("model.jl")
let th=range(0,2pi;length=161);x=.5 .+.5cos.(th);y=.5*.12*sin.(th);x[end]=x[1];y[end]=y[1];b=basis(x,y);g=b.g0+0;v=cosd(3)*b.u0+sind(3)*b.u9;end
z0=vcat(zeros(NM),FLAP0);SGN[]=let b=basis(section(z0,1)...);sign(b.g0+.03b.g9);end;println("panel nodes ",length(X0),", circulation sign ",SGN[])
for k in 1:6
    x,y=section(z0,k);xf,yf=readsec(k);s1,s2=sides(x,y),sides(xf,yf);q=range(.002,.99;length=300);dist=maximum(abs(lin(s2[j]...,s1[j][1][i])-s1[j][2][i]) for j in 1:2 for i in 2:length(s1[j][1])-1)
    b=basis(x,y);S=stored(k);a=[s[1] for s in S];c=[s[2] for s in S];ci=[cli(b,v) for v in a];M=hcat(ci,-ones(length(a)));lam,loss=M\c
    @printf("p%d section within %.1e of the file's; %d stored runs, lift = %.4f x potential lift - %.4f (largest miss %.5f); potential lift at the first angle %.4f, solver's %.4f\n",k,dist,length(S),lam,loss,maximum(abs,M*[lam,loss]-c),ci[1],c[1])
    m=argmin(abs.(c.-CL0[k]));low(i)=lows(x,y,1 .-speed(b,a[i],c[i]).^2);off=S[m][3]-low(m)
    println("     correction by stretch, upper ",join([@sprintf("%+.3f",v) for v in off[1:NW÷2]]," "));println("     correction by stretch, lower ",join([@sprintf("%+.3f",v) for v in off[NW÷2+1:end]]," "))
    for i in eachindex(S);p=low(i)+off;w=argmin(S[i][3]);w2=argmin(p);@printf("     angle %+.3f lift %.4f: lowest %.4f (stretch %d), model %.4f (%d); largest miss in any stretch below -0.1: %.4f\n",a[i]-a[m],c[i],S[i][3][w],w,p[w2],w2,maximum(abs(p[j]-S[i][3][j]) for j in 1:NW if S[i][3][j]<-.1));end
end
