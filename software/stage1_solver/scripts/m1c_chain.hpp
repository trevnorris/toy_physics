#pragma once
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
 int L,S,W,V; double lo,hi,H,eta; mt19937_64 rng;
 vector<array<int,5>> up,dn;vector<array<Z,5>> U;
 vector<array<double,2>> b,db; vector<double> hit;
 double unif(){return (rng()>>11)*0x1.0p-53;}
 Z haar(){double x,y,n;do{x=2*unif()-1;y=2*unif()-1;n=x*x+y*y;}while(n>=1||n==0);return {(x*x-y*y)/n,2*x*y/n};}
 Chain(int l,int spatial,int w,double low,double high,double width,double offset,bool hot,uint64_t seed):
 L(l),S(spatial),W(w),V(l*spatial*spatial*spatial*w),lo(low),hi(high),H(width),eta(offset),rng(seed),up(V),dn(V),U(V),b(W),db(W),hit(8193){
  int stride=1;
  for(int d=0;d<5;++d){int extent=d==4?W:(d==0?L:S);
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
};
