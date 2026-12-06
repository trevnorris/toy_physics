// Gauge transport agrees with |z(x+mu)-U(x,mu)z(x)|^2. Periodic in all directions.
#include <array>
#include <complex>
#include <cmath>
#include <vector>
using Z=std::complex<double>;
struct DW {
 int l,w,v;std::vector<std::array<int,5>> up,dn;
 std::vector<std::array<Z,5>> f,b; std::vector<double> mass;
 DW(int L,int W,const Z* links):l(L),w(W),v(L*L*L*L*W),up(v),dn(v),f(v),b(v),mass(v){
  int step=1;for(int d=0;d<5;++d){int n=d==4?w:l;
   for(int x=0;x<v;++x){int k=x/step%n;up[x][d]=x+(k==n-1?1-n:1)*step;
    dn[x][d]=x+(k==0?n-1:-1)*step;
    f[x][d]=-.5*std::conj(links[5*x+d]);b[x][d]=-.5*links[5*dn[x][d]+d];}
   step*=n;}
 }
 // Upper/lower blocks gamma_d=(0,A;A^dag,0), A=(sigma1,sigma2,sigma3,iI);
 // gamma_w=diag(1,1,-1,-1) labels the leaflets. Gauge phases commute with A.
 template<int d> void direction(int x,Z* y,const Z* in,int adj)const{
  const Z* fwd=in+4*up[x][d];const Z* back=in+4*dn[x][d];
  if constexpr(d==4){
   for(int s=0;s<4;++s){int sign=(s<2?1:-1)*adj;
    y[s]+=sign==1?2.*b[x][d]*back[s]:2.*f[x][d]*fwd[s];}
  }else{
   auto act=[&](const Z* p,Z coef,int sign){
    Z a0,a1;
    if constexpr(d==0){a0=p[3];a1=p[2];}
    if constexpr(d==1){a0=Z(0,-1)*p[3];a1=Z(0,1)*p[2];}
    if constexpr(d==2){a0=p[2];a1=-p[3];}
    if constexpr(d==3){a0=Z(0,1)*p[2];a1=Z(0,1)*p[3];}
    Z u0=coef*(p[0]+double(sign)*a0),u1=coef*(p[1]+double(sign)*a1);
    y[0]+=u0;y[1]+=u1;
    if constexpr(d==0){y[2]+=double(sign)*u1;y[3]+=double(sign)*u0;}
    if constexpr(d==1){y[2]+=double(sign)*Z(0,-1)*u1;y[3]+=double(sign)*Z(0,1)*u0;}
    if constexpr(d==2){y[2]+=double(sign)*u0;y[3]-=double(sign)*u1;}
    if constexpr(d==3){y[2]+=double(sign)*Z(0,-1)*u0;y[3]+=double(sign)*Z(0,-1)*u1;}
   };
   act(fwd,f[x][d],-adj);act(back,b[x][d],adj);
  }
 }
 void apply(const Z* in,Z* out,int adj)const{
  for(int x=0;x<v;++x){Z *y=out+4*x;
   for(int s=0;s<4;++s)y[s]=(5+mass[x])*in[4*x+s];
   direction<0>(x,y,in,adj);direction<1>(x,y,in,adj);direction<2>(x,y,in,adj);
   direction<3>(x,y,in,adj);direction<4>(x,y,in,adj);
  }
 }
};
extern "C" {
 void* construct(int l,int w,const Z* u){return new DW(l,w,u);}
 void release(void*p){delete static_cast<DW*>(p);}
 void setmass(void*p,const double*m){auto &d=*static_cast<DW*>(p);for(int i=0;i<d.v;++i)d.mass[i]=m[i/(d.v/d.w)];}
 void multiply(void*p,const Z* x,Z* y,int adj){static_cast<DW*>(p)->apply(x,y,adj);}
}
