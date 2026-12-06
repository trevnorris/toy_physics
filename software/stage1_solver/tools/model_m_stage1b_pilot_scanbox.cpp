#define main slab_sampler_main
#include "model_m_stage1b_pilot_mc.cpp"
#undef main
int main(int argc,char**argv){
 if(argc!=6)return 2;int l=stoi(argv[1]),h=stoi(argv[2]);double b=stod(argv[3]);
 Chain c(l,l,b,b,0,0,h,stoull(argv[4]));
 for(int k=0;k<240;++k){c.sweep();
  if(k==175||k==239)c.configuration(string(argv[5])+"-"+to_string(k)+".bin");}
 return 0;
}
