// Long forward/reverse restrained paths near the candidate-A ambiguity.
#define main primary_sampler_cli
#include "model_m_stage1b_pilot_mc.cpp"
#undef main
// Reuse the first restraint implementation from its separate shared object.
void restrained(Chain&, double, double, double, double&);
double global(Chain&);
int main(int argc,char**argv){
 if(argc!=8)return 2;
 int l=stoi(argv[1]),hot=stoi(argv[2]);double beta=stod(argv[3]),low=stod(argv[4]),high=stod(argv[5]);
 Chain c(l,l,1,1,0,0,hot,stoull(argv[6]));ofstream f(argv[7],ios::binary);
 double mean=global(c);
 for(int i=0;i<45;++i){int j=hot?i:44-i;double t=low+(high-low)*j/44.;
  for(int b=0;b<192;++b)restrained(c,t,beta,6,mean);
  mean=global(c);
  for(int s=0;s<320;++s){restrained(c,t,beta,6,mean);double row[]={t,mean};f.write((char*)row,sizeof(row));}
  f.flush();
 }return f?0:3;
}
