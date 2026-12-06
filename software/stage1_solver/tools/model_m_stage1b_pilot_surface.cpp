// Ratios of neighboring Wilson source surfaces in the exact compact-U(1) character expansion.
#define main primary_sampler_cli
#include "model_m_stage1b_pilot_mc.cpp"
#undef main
struct Dual {
 Chain c; int id[5][5]{};vector<array<int,10>> n;vector<int> layer_no;
 // log[I_(j+1)(beta)/I_j(beta)] for j >= 0, by layer and plaquette plane.
 vector<array<array<double,32>,10>> ratio;int wall,plane;
 Dual(int l,int w,double lo,double hi,double H,uint64_t seed):
  c(l,w,lo,hi,H,0,false,seed),n(c.V),layer_no(c.V),ratio(w),wall(w/2),plane(0){
  for(int i=0;i<c.V;++i)layer_no[i]=c.layer(i);
  int p=0;for(int m=0;m<5;++m)for(int k=m+1;k<5;++k)id[m][k]=id[k][m]=p++;
  for(int j=0;j<w;++j)for(int m=0;m<5;++m)for(int k=m+1;k<5;++k)
   for(int v=0;v<32;++v){double b=c.b[j][k==4];
    ratio[j][id[m][k]][v]=log(cyl_bessel_i(v+1,b)/cyl_bessel_i(v,b));}
 }
 double logratio(int site,int p,int step)const{
  int z=n[site][p];int index=(step==1?(z>=0?z:-z-1):(z>0?z-1:-z));
  if(index>=32)throw runtime_error("Bessel lookup support");double r=ratio[layer_no[site]][p][index];
  return ((step==1&&z>=0)||(step==-1&&z<=0))?r:-r;
 }
 void sweep(){
  for(int site=0;site<c.V;++site)for(int a=0;a<5;++a)for(int b=a+1;b<5;++b)for(int d=b+1;d<5;++d){
   int pa=id[b][d],pb=id[a][d],pd=id[a][b],dir=(c.rng()&1)?1:-1;
   int sa=c.up[site][a],sb=c.up[site][b],sd=c.up[site][d];
   double r=logratio(sa,pa,dir)+logratio(site,pa,-dir)+logratio(sb,pb,-dir)+logratio(site,pb,dir)
           +logratio(sd,pd,dir)+logratio(site,pd,-dir);
   if(r>=0||c.unif()<exp(r)){
    n[sa][pa]+=dir;n[site][pa]-=dir;n[sb][pb]-=dir;n[site][pb]+=dir;n[sd][pd]+=dir;n[site][pd]-=dir;
   }
  }
  // Include the ten harmonic two-cycles of the periodic torus.
  for(int a=0;a<5;++a)for(int b=a+1;b<5;++b){
   int start=c.rng()%c.V,x=start,planeId=id[a][b],dir=(c.rng()&1)?1:-1;
   double r=0;vector<int> sites;for(int i=0;i<(a==4?c.W:c.L);++i){
    int y=x;for(int j=0;j<(b==4?c.W:c.L);++j){sites.push_back(y);r+=logratio(y,planeId,dir);y=c.up[y][b];}x=c.up[x][a];}
   if(r>=0||c.unif()<exp(r))for(int site:sites)n[site][planeId]+=dir;
  }
 }
 int inserted(int area)const{return wall*(c.V/c.W)+(area/c.L)*c.L+(area%c.L);}
};
int main(int argc,char**argv){
 if(argc!=9)return 2;int l=stoi(argv[1]),w=stoi(argv[2]),rev=stoi(argv[6]);int total=l*(l/2);
 Dual d(l,w,stod(argv[3]),stod(argv[4]),stod(argv[5]),stoull(argv[7]));ofstream out(argv[8],ios::binary);
 if(rev)for(int j=0;j<total;++j)d.n[d.inserted(j)][d.plane]++;
 for(int j=0;j<64;++j)d.sweep();
 for(int s=0;s<total;++s){
  int step=rev?total-1-s:s,delta=rev?-1:1,loc=d.inserted(step);
  for(int j=0;j<8;++j)d.sweep();
  for(int j=0;j<48;++j){d.sweep();double row[]={double(step),d.logratio(loc,d.plane,delta)};
   out.write((char*)row,sizeof(row));}
  d.n[loc][d.plane]+=delta;out.flush();
 }
 return out?0:3;
}
