// Recurrence for a Taylor step in conformal time. E=exp(-eta*t) is
// reinitialized every step and E'=-eta*a*E is used inside each local series.
#include <quadmath.h>
using Quad=__float128;
using QState=std::array<Quad,4>;
constexpr int order=18;
using Poly=std::array<Quad,order+1>;
static Quad conv(const Poly &x,const Poly &y,int k){
    Quad sum=0;
    for(int j=0;j<=k;j++)sum+=x[j]*y[k-j];
    return sum;
}
static History quad_history(int n,Real rate,Real fraction,Real tolerance){
    const Quad rad=1.Q/10000,matter=1.Q/10,start=1.Q/10000000;
    const Quad com=(n==4?rad:matter)*fraction,eta=rate;
    const Quad p0=sqrtq(rad+(n==4?com:0)+(matter+(n==3?com:0))*start-.5Q*start*start*start*start);
    QState state={start,p0,0,0};
    Quad h=start/p0,amax=start,turn=-1;
    while(true){
        auto [a,p,y,loss]=state;
        Quad vac=.5Q*expq(-y),an=a*a*a*(n==4?a:1),rest=vac*an/com;
        Quad H=p/(a*a);
        if(loss>1)return {false,false,(Real)turn,(Real)(y/eta),0};
        if(p<0 && a<amax*1e-8Q && 1-loss>rest)
            return {true,true,(Real)turn,(Real)(y/eta),(Real)rest};
        if(p>0 && y>50 && eta>4*H && 1-loss>rest*eta/(eta-n*H))
            return {true,false,(Real)turn,(Real)(y/eta),(Real)(rest*eta/(eta-n*H))};
        h=fminq(h,.45Q*a/(fabsq(p)+1e-99Q));
        if(y<160)h=fminq(h,3/(eta*a));
        Poly A{},P{},Y{},L{},E{},A2{},A3{},A3E{},A4E{};
        A[0]=a;P[0]=p;Y[0]=y;L[0]=loss;E[0]=expq(-y);
        for(int k=0;k<order;k++){
            Quad step=h/(k+1);
            A2[k]=conv(A,A,k);A3[k]=conv(A2,A,k);A3E[k]=conv(A3,E,k);
            A4E[k]=conv(A3E,A,k);
            A[k+1]=step*P[k];Y[k+1]=step*eta*A[k];E[k+1]=-step*eta*conv(A,E,k);
            P[k+1]=step*((k==0?matter/2:0)+(n==3?com*((k==0?1:0)-L[k])/2:0)-A3E[k]);
            L[k+1]=step*.5Q*eta*(n==3?A4E[k]:conv(A4E,A,k))/com;
        }
        QState next=state;
        Quad error=0;
        int j=0;
        for(const Poly *series:{&A,&P,&Y,&L}){
            Quad inc=0;for(int k=order;k>=1;k--)inc+=(*series)[k];
            next[j]+=inc;
            Quad scale=(j==0?start:j==1?.001Q:1.Q)+fabsq(state[j])+fabsq(next[j]);
            error=fmaxq(error,(fabsq((*series)[order])+fabsq((*series)[order-1]))/(tolerance*scale));
            j++;
        }
        if(!finiteq(error)||h==0)throw std::runtime_error("nonfinite series");
        if(error<1 && next[0]>0){
            if(p>0 && next[1]<=0)turn=(y+(next[2]-y)*p/(p-next[1]))/eta;
            amax=fmaxq(amax,next[0]);state=next;
        }
        h*=next[0]<=0?.25Q:std::clamp(.8L*std::pow(std::max((Real)error,1e-38L),-1.L/(order-1)),.15L,2.5L);
    }
}
