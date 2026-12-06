// A separate comoving exposure and conformal velocity stay regular through H=0.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
using Real=long double;
using State=std::array<Real,4>;  // a, da/dtau, eta*t, exposure / initial bath
constexpr Real ai=1e-7L, R=1e-4L, M=.1L, D=-.5L;
struct History {bool positive; bool crunch; Real turn; Real end; Real bound;};
struct Model {
    int n;
    Real eta,f,tol;
    Real com() const {return f*(n==4?R:M);}
    State deriv(const State &s) const {
        const auto [a,p,y,loss]=s;
        const Real v=D*std::exp(-y);
        return {p,(M+(n==3?com()*(1-loss):0))/2+2*v*a*a*a,
                eta*a,(-v)*eta*(n==3?a*a*a*a:a*a*a*a*a)/com()};
    }
    History integrate() const {
        Real p0=std::sqrt(R+(n==4?com():0)+(M+(n==3?com():0))*ai+D*ai*ai*ai*ai);
        State s={ai,p0,0,0};
        Real h=.01L*std::min(ai/p0,1/(eta*ai)),amax=ai,turn=-1;
        // Cash-Karp embedded fifth/fourth-order pair, exact rational coefficients.
        const Real b[6][5]={{},{1.L/5},{3.L/40,9.L/40},{3.L/10,-9.L/10,6.L/5},
            {-11.L/54,5.L/2,-70.L/27,35.L/27},
            {1631.L/55296,175.L/512,575.L/13824,44275.L/110592,253.L/4096}};
        const Real c[6]={37.L/378,0,250.L/621,125.L/594,0,512.L/1771};
        const Real d[6]={2825.L/27648,0,18575.L/48384,13525.L/55296,277.L/14336,1.L/4};
        for (;;) {
            const auto [a,p,y,loss]=s;
            const Real t=y/eta, H=p/(a*a);
            if(loss>1) return {false,false,turn,t,0};
            const Real density_bound=-D*std::exp(-y)*std::pow(a,n)/com();
            if(p<0 && a<amax*1e-8L && 1-loss>density_bound)
                return {true,true,turn,t,density_bound};
            // On a positive expanding branch H decreases. Radiation+dust redshift
            // at most as a^-4; eta>4H prevents a late negative-vacuum turnaround.
            if(p>0 && y>48 && eta>4*H && 1-loss>density_bound*eta/(eta-n*H))
                return {true,false,turn,t,density_bound*eta/(eta-n*H)};
            h=std::min(h,.22L*a/(std::abs(p)+1e-99L));
            if(y<80) h=std::min(h,2/(eta*a));
            State k[6],v=s,delta={};
            for(int i=0;i<6;i++) {
                State stage=s;
                for(int j=0;j<i;j++)for(int m=0;m<4;m++)stage[m]+=h*b[i][j]*k[j][m];
                k[i]=deriv(stage);
                for(int m=0;m<4;m++){v[m]+=h*c[i]*k[i][m];delta[m]+=h*(c[i]-d[i])*k[i][m];}
            }
            Real err=0;
            for(int m=0;m<4;m++){
                const Real scale=(m==0?ai:m==1?p0:m==2?1.L:1.L)+std::max(std::abs(s[m]),std::abs(v[m]));
                err=std::max(err,std::abs(delta[m])/(tol*scale));
            }
            if(!std::isfinite(err)||!std::isfinite(v[2])||h<=0)throw std::runtime_error("nonfinite conformal step");
            if(err<=1 && v[0]>0) {
                if(p>0 && v[1]<=0)turn=(y+(v[2]-y)*p/(p-v[1]))/eta;
                amax=std::max(amax,v[0]);s=v;
            }
            if(v[0]<=0)h*=.25L;
            else h*=std::clamp(.9L*std::pow(std::max(err,1e-20L),-.2L),.2L,3.L);
        }
    }
};
#include "series.hpp"
int main(int argc,char **argv){
    if(argc==5){
        auto v=quad_history(std::atoi(argv[1]),std::stold(argv[2]),std::stold(argv[3]),std::stold(argv[4]));
        std::cout<<v.positive<<" "<<v.crunch<<"\n";return 0;
    }
    if(argc!=4 || std::numeric_limits<Real>::digits<64)return 2;
    int n=std::atoi(argv[1]);Real eta=std::stold(argv[2]),tol=std::stold(argv[3]);
    bool extended=tol<1e-18L;
    auto history=[&](Real f){return extended?quad_history(n,eta,f,tol):Model{n,eta,f,tol}.integrate();};
    Real hi=1,lo=0;
    while(!history(hi).positive) {
        lo=hi;hi*=4;if(hi>1e55L)throw std::runtime_error("unbracketed fraction");
    }
    if(lo==0) {lo=hi/4;while(history(lo).positive){hi=lo;lo/=4;}}
    while(hi/lo-1>3e-9L) {
        Real mid=std::sqrt(lo*hi);
        if(history(mid).positive)hi=mid;else lo=mid;
    }
    History end=history(hi);
    std::cout<<std::setprecision(18)<<lo<<" "<<hi<<" "<<end.crunch<<" "<<end.turn<<" "<<end.end<<" "<<end.bound<<" "<<(extended?113:std::numeric_limits<Real>::digits)<<"\n";
}
