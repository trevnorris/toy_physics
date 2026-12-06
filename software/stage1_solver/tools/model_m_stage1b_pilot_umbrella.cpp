// Thermodynamic integration of a quadratic restraint on the global plaquette.
// This program uses the same link, staple and periodic torus definitions as the primary chains.
#define main original_sampler_entry
#include "model_m_stage1b_pilot_mc.cpp"
#undef main
double global(Chain &c){auto p=c.plaquettes();double m=0;for(int i=0;i<c.W;++i)m+=(.6*p[2*i]+.4*p[2*i+1])/c.W;return m;}
void restrained(Chain &c,double target,double beta,double k,double &mean){
 double count=10.*c.V;
 for(int x=0;x<c.V;++x)for(int d=0;d<5;++d){
  Z s=c.staple(x,d),v=c.U[x][d];double t=1.6*c.unif()-.8;
  Z trial=(c.rng()&1)?c.haar():v*Z((1-t*t)/(1+t*t),2*t/(1+t*t));
  double de=real(conj(trial-v)*s),log_ratio=de*(beta-k*(mean-target+de/(2*count)));
  if(log_ratio>=0||c.unif()<exp(log_ratio)){v=trial;mean+=de/count;}
  double n=norm(s);if(n>1e-25)v=(s*s/n)*conj(v);c.U[x][d]=v/abs(v);
 }
}
int main(int argc,char**argv){
 if(argc!=8)return 2;int l=stoi(argv[1]),hot=stoi(argv[2]);double beta=stod(argv[3]),low=stod(argv[4]),high=stod(argv[5]);
 Chain c(l,l,1,1,0,0,hot,stoull(argv[6]));ofstream f(argv[7],ios::binary);double mean=global(c),k=6.;
 for(int window=0;window<23;++window){
  int j=hot?window:22-window;double target=low+(high-low)*j/22.;
  for(int s=0;s<48;++s)restrained(c,target,beta,k,mean);mean=global(c);
  for(int s=0;s<80;++s){restrained(c,target,beta,k,mean);double row[]={target,mean};f.write((char*)row,sizeof(row));}
  f.flush();
 }if(!f)return 3;return 0;
}
