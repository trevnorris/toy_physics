// Conditional two-time-slice integration for the gauge-invariant static source pair.
#define main primary_sampler_cli
#include "model_m_stage1b_pilot_mc.cpp"
#undef main
void interior_sweep(Chain&c,int origin){
 for(int x=0;x<c.V;++x)for(int d=0;d<5;++d){
  if(d!=0&&((x%c.L+origin)%2==0))continue;
  Z s=c.staple(x,d),v=c.U[x][d];double t=1.6*c.unif()-.8;
  Z trial=(c.rng()&1)?c.haar():v*Z((1-t*t)/(1+t*t),2*t/(1+t*t));
  double de=real(conj(trial-v)*s);if(de>=0||c.unif()<exp(de))v=trial;
  double n=norm(s);if(n>1e-25)v=s*s/n*conj(v);c.U[x][d]=v/abs(v);
 }
}
Z hitlink(const Chain &c,int x){
 Z z=c.staple(x,0);double k=abs(z);if(k==0)return 0.;
 double p=min(k*256,8191.99999);int j=int(p);return z*((c.hit[j]+(p-j)*(c.hit[j+1]-c.hit[j]))/k);
}
int main(int argc,char**argv){
 if(argc!=10)return 2;int L=stoi(argv[1]),W=stoi(argv[2]),start=stoi(argv[6]),inner=stoi(argv[7]),outer=stoi(argv[8]);
 Chain c(L,W,stod(argv[3]),stod(argv[4]),stod(argv[5]),0,start,831907+53*L+317*W+start+int(1000*stod(argv[3]))+int(100*stod(argv[5])));
 ofstream f(argv[9],ios::binary);
 int sites=c.V/L,nt=L/2,nr=L/2;for(int j=0;j<100;++j)c.sweep();
 vector<Z> acc(sites*3*nr*nt),raw(sites*nt),hit(sites*nt);
 for(int it=0;it<outer;++it){
  for(int j=0;j<3;++j)c.sweep();int o=it%2;fill(acc.begin(),acc.end(),Z(0));
  for(int j=0;j<inner;++j){
   interior_sweep(c,o);
   for(int i=0;i<sites;++i)for(int t=0;t<nt;++t){
    int x=i*L+((2*t+o)%L),y=c.up[x][0];
    raw[i*nt+t]=c.U[x][0]*c.U[y][0];hit[i*nt+t]=hitlink(c,x)*hitlink(c,y);}
   for(int i=0;i<sites;++i)for(int d=1;d<=3;++d){int y=i*L;
    for(int r=0;r<nr;++r){y=c.up[y][d];int base=((i*3+d-1)*nr+r)*nt;
     for(int t=0;t<nt;++t){
      Z a=hit[i*nt+t],b=hit[y/L*nt+t];
      acc[base+t]+=r==0?.5*(a*conj(raw[y/L*nt+t])+raw[i*nt+t]*conj(b)):a*conj(b);
     }
    }
   }
  }
  vector<double> rec(W*nr);
  for(int i=0;i<sites;++i)for(int d=0;d<3;++d)for(int r=0;r<nr;++r){
   int base=((i*3+d)*nr+r)*nt;Z product=1.;
   for(int t=0;t<nt;++t)product*=acc[base+t]/double(inner);
   rec[c.layer(i*L)*nr+r]+=real(product)/(3.*L*L*L);
  }
  f.write((char*)rec.data(),rec.size()*sizeof(double));f.flush();
 }return f?0:3;
}
