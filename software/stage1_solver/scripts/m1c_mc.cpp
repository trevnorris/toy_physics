// Rectangular periodic Wilson sampler. Each source measurement retains its two line estimators.
#include "m1c_chain.hpp"
void winding_start(Chain& c) {
 const double phi=2*acos(-1.)/(c.L*c.S);
 for(int x=0;x<c.V;x++){
  int t=x%c.L, j=(x/c.L)%c.S;
  c.U[x][1]=polar(1.,phi*t);
  if(t==c.L-1)c.U[x][0]=polar(1.,-phi*c.L*j);
 }
}
void source_lines(const Chain& c,ofstream& stream){
 for(int w:{0,c.W/2})for(int sp=0;sp<c.S*c.S*c.S;sp++){
  Z raw=1.,hit=1.;
  for(int t=0;t<c.L;t++){
   int x=(w*c.S*c.S*c.S+sp)*c.L+t;Z s=c.staple(x,0);double k=abs(s);
   double p=min(k*256.,8191.999999);int i=int(p);double m=c.hit[i]+(p-i)*(c.hit[i+1]-c.hit[i]);
   raw*=c.U[x][0];hit*=k>0?s*(m/k):Z(0);
  }
  Z pair[]={raw,hit};stream.write(reinterpret_cast<const char*>(pair),sizeof(pair));
 }
}
int main(int argc,char**argv){
 if(argc!=14)return 2;
 string kind=argv[1],folder=argv[2]; int lt=stoi(argv[3]),ls=stoi(argv[4]),lw=stoi(argv[5]);
 double lo=stod(argv[6]),hi=stod(argv[7]),h=stod(argv[8]);int winding=stoi(argv[9]);
 int burn=stoi(argv[10]),samples=stoi(argv[11]),stride=stoi(argv[12]);
 filesystem::create_directories(folder);
 Chain c(lt,ls,lw,lo,hi,h,0,false,stoull(argv[13]));if(winding)winding_start(c);
 ofstream ps(folder+"/layers.bin",ios::binary);
 ofstream lines;if(kind=="static")lines.open(folder+"/lines.bin",ios::binary);
 for(int step=1;step<=burn+stride*samples;step++){
  c.sweep();
  if(step%stride==0){auto vals=c.plaquettes();ps.write((char*)vals.data(),sizeof(double)*vals.size());}
  if(step>=burn && (step-burn)%stride==0){
   int i=(step-burn)/stride;
   if(kind=="static" && i>0)source_lines(c,lines);
   if((kind=="static" && i%(samples/4)==0) || (kind!="static" && (i==0 || i==samples)))
    c.configuration(folder+"/links-"+to_string(i)+".bin");
  }
 }
 if(!ps || (kind=="static"&&!lines))return 3;
 return 0;
}
