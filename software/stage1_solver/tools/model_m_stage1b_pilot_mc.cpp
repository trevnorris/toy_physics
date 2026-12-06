// Compact five-dimensional Wilson action. Site order is (w,z,y,x,t), t fastest.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using Z=std::complex<double>;
using namespace std;
struct Chain {
 int L,W,V; double lo,hi,H,eta; mt19937_64 rng;
 vector<array<int,5>> up,dn;vector<array<Z,5>> U;
 vector<array<double,2>> b,db; vector<double> hit;
 double unif(){return (rng()>>11)*0x1.0p-53;}
 Z haar(){double x,y,n;do{x=2*unif()-1;y=2*unif()-1;n=x*x+y*y;}while(n>=1||n==0);return {(x*x-y*y)/n,2*x*y/n};}
 Chain(int l,int w,double low,double high,double width,double offset,bool hot,uint64_t seed):
 L(l),W(w),V(l*l*l*l*w),lo(low),hi(high),H(width),eta(offset),rng(seed),up(V),dn(V),U(V),b(W),db(W),hit(8193){
  int stride=1;
  for(int d=0;d<5;++d){int extent=d==4?W:L;
   for(int x=0;x<V;++x){int j=x/stride%extent;
    up[x][d]=x+(j+1<extent?stride:-(extent-1)*stride);
    dn[x][d]=x+(j>0?-stride:(extent-1)*stride);U[x][d]=hot?haar():Z(1);}
   stride*=extent;
  }
  for(int i=0;i<=8192;++i){double z=i/256.;hit[i]=cyl_bessel_i(1,z)/cyl_bessel_i(0,z);}
  profile(low,high);
 }
 pair<double,double> shape(double w) const{
  if(H==0)return {0,0};
  double pi=acos(-1.),a=1./3.,z=asinh(1/a)*tan(pi*(w+eta)/W)/tan(pi*H/(2*W));
  if(abs(z)>40)return {0,0};
  double y=a*sinh(z),f=1/(1+y*y),zc=abs(z)<1e-8?1:z/tanh(z);
  return {f,2*f*(1-f)*zc*pi/(W*sin(pi*H/W))};
 }
 void profile(double low,double high){lo=low;hi=high;
  for(int w=0;w<W;++w)for(int k=0;k<2;++k){
   auto [f,der]=shape(w+.5*k);b[w][k]=lo+(hi-lo)*f;db[w][k]=(hi-lo)*der;}
 }
 int layer(int x)const{return x/(V/W);}
 Z staple(int x,int mu) const{
  Z out=0.;int w=layer(x);
  for(int nu=0;nu<5;++nu)if(nu!=mu){
   int y=dn[x][nu],t=(mu==4||nu==4);
   out+=b[w][t]*U[x][nu]*U[up[x][nu]][mu]*conj(U[up[x][mu]][nu]);
   out+=b[nu==4?(w+W-1)%W:w][t]*conj(U[y][nu])*U[y][mu]*U[up[y][mu]][nu];
  }return out;
 }
 void sweep(){
  for(int x=0;x<V;++x)for(int d=0;d<5;++d){
   Z s=staple(x,d),v=U[x][d];
   double t=1.6*unif()-.8;Z trial=(rng()&1)?haar():v*Z((1-t*t)/(1+t*t),2*t/(1+t*t));
   double delta=real(conj(trial-v)*s);
   if(delta>=0||unif()<exp(delta))v=trial;
   double n=norm(s);if(n>1e-25)v=(s*s/n)*conj(v);
   U[x][d]=v/abs(v);
  }
 }
 Z plaq(int x,int m,int n) const{return U[x][m]*U[up[x][m]][n]*conj(U[up[x][n]][m]*U[x][n]);}
 vector<double> plaquettes() const{
  vector<double> out(2*W);
  for(int x=0;x<V;++x){int w=layer(x);for(int m=0;m<5;++m)for(int n=m+1;n<5;++n)
   out[2*w+(n==4)]+=real(plaq(x,m,n));}
  for(int w=0;w<W;++w){out[2*w]/=6.*(V/W);out[2*w+1]/=4.*(V/W);}return out;
 }
 void configuration(const string& path) const{
  ofstream f(path,ios::binary);for(auto& site:U)for(Z z:site){
   double vals[]={z.real(),z.imag()};f.write((char*)vals,sizeof(vals));}
  if(!f)throw runtime_error("config output");
 }
 void slab_sample(ofstream &f,int sweepNo)const{
  auto ps=plaquettes();vector<Z> raw(V/L),multi(V/L);
  const int t0=sweepNo%L,rr=L/2;vector<array<double,6>> fields(V/L);
  for(int i=0;i<V/L;++i){
   Z p=1.,m=1.;for(int t=0;t<L;++t){int x=i*L+t;Z s=staple(x,0);double k=abs(s);
    double pos=min(k*256,8191.99999);int j=int(pos);double r=hit[j]+(pos-j)*(hit[j+1]-hit[j]);
    p*=U[x][0];m*=k>0?s*(r/k):Z(0);}
   raw[i]=p;multi[i]=m;
   for(int n=1;n<=3;++n){fields[i][n-1]=imag(plaq(i*L+t0,0,n));fields[i][n+2]=imag(plaq(i*L+t0,n,4));}
  }
  // Per layer: two plaquettes, then four observables per distance:
  // Polyakov pair, <F_0i F_0i>, <F_iw F_iw> (displaced along j != i), rectangular loop T=2.
  vector<double> rec(W*(2+4*rr));double spatial=L*L*L;
  for(int w=0;w<W;++w){rec[w*(2+4*rr)]=ps[2*w];rec[w*(2+4*rr)+1]=ps[2*w+1];}
  for(int i=0;i<V/L;++i){int x=i*L+t0,base=layer(x)*(2+4*rr)+2;
   for(int dir=1;dir<=3;++dir){int y=x,y2=up[up[x][0]][0];Z bottom=1,top=1;
    for(int r=1;r<=rr;++r){
     bottom*=U[y][dir];top*=U[y2][dir];y=up[y][dir];y2=up[y2][dir];int j=y/L,k=base+4*(r-1);
     double poly=r==1?.5*real(multi[i]*conj(raw[j])+raw[i]*conj(multi[j])):real(multi[i]*conj(multi[j]));
     rec[k]+=poly/(3*spatial);
     for(int d=0;d<3;++d)if(d!=dir-1){
      rec[k+1]+=fields[i][d]*fields[j][d]/(6*spatial);
      rec[k+2]+=fields[i][d+3]*fields[j][d+3]/(6*spatial);}
     Z side=U[y][0]*U[up[y][0]][0]*conj(U[x][0]*U[up[x][0]][0]);
     rec[k+3]+=real(bottom*side*conj(top))/(3*spatial);
    }
   }
  }
  f.write((char*)rec.data(),rec.size()*sizeof(double));if(!f)throw runtime_error("sample output");
 }
};
int main(int argc,char**argv){
 if(argc!=14)return 2;
 string mode=argv[1],dest=argv[2];int l=stoi(argv[3]),w=stoi(argv[4]);
 bool hot=stoi(argv[5]);uint64_t seed=stoull(argv[6]);int burn=stoi(argv[7]),samples=stoi(argv[8]),gap=stoi(argv[9]);
 double low=stod(argv[10]),high=stod(argv[11]),h=stod(argv[12]),eta=stod(argv[13]);
 filesystem::create_directories(dest);Chain c(l,w,low,high,h,eta,hot,seed);
 ofstream f(dest+"/series.bin",ios::binary);ofstream meta(dest+"/layout.txt");meta<<setprecision(17);
 if(mode=="hom"){
  vector<double> levels={.55,.64,.68,.70,.72,.73,.735,.74,.745,.75,.76,.78,.82,.9,1.0};
  if(!hot)reverse(levels.begin(),levels.end());
  for(double beta:levels){
   c.profile(beta,beta);for(int s=0;s<burn;++s)c.sweep();
   for(int k=0;k<samples;++k){for(int s=0;s<gap;++s)c.sweep();auto p=c.plaquettes();
    double mean=0;for(int a=0;a<w;++a)mean+=(.6*p[2*a]+.4*p[2*a+1])/w;
    double row[]={beta,mean};f.write((char*)row,sizeof(row));}
   f.flush();meta<<beta<<'\n';meta.flush();
  }
 }else if(mode=="slab"){
  for(int j=0;j<w;++j){meta<<j<<' '<<c.b[j][0]<<' '<<c.b[j][1]<<' '<<c.db[j][0]<<' '<<c.db[j][1]<<'\n';}
  for(int s=0;s<burn;++s)c.sweep();
  for(int k=0;k<samples;++k){for(int s=0;s<gap;++s)c.sweep();c.slab_sample(f,k);
   if(l==6 && w==16 && eta==0 && (h==6 || h==0) && (k==samples/2-1||k==samples-1))
    c.configuration(dest+"/config-"+to_string(k)+".bin");}
 }else return 3;
 if(!f||!meta)throw runtime_error("write failed");return 0;
}
