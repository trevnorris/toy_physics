#include "m1c_chain.hpp"
struct Dual {
 Chain c; int id[5][5]{};vector<array<int,10>> n;vector<int> layer_no;
 // log[I_(j+1)(beta)/I_j(beta)] for j >= 0, by layer and plaquette plane.
 vector<array<array<double,32>,10>> ratio;int wall,plane;
 Dual(int l,int s,int w,double lo,double hi,double H,uint64_t seed):
  c(l,s,w,lo,hi,H,0,false,seed),n(c.V),layer_no(c.V),ratio(w),wall(w/2),plane(0){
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
 void site_cubes(int site){
  for(int a=0;a<5;++a)for(int b=a+1;b<5;++b)for(int d=b+1;d<5;++d){
   int pa=id[b][d],pb=id[a][d],pd=id[a][b],dir=(c.rng()&1)?1:-1;
   int sa=c.up[site][a],sb=c.up[site][b],sd=c.up[site][d];
   double r=logratio(sa,pa,dir)+logratio(site,pa,-dir)+logratio(sb,pb,-dir)+logratio(site,pb,dir)
           +logratio(sd,pd,dir)+logratio(site,pd,-dir);
   if(r>=0||c.unif()<exp(r)){
    n[sa][pa]+=dir;n[site][pa]-=dir;n[sb][pb]-=dir;n[site][pb]+=dir;n[sd][pd]+=dir;n[site][pd]-=dir;
   }
  }
 }
 int extent(int d)const{return d==0?c.L:(d==4?c.W:c.S);}
 void global(){
  for(int site=0;site<c.V;++site)site_cubes(site);
  // Include the ten harmonic two-cycles of the periodic torus.
  for(int a=0;a<5;++a)for(int b=a+1;b<5;++b){
   int start=c.rng()%c.V,x=start,planeId=id[a][b],dir=(c.rng()&1)?1:-1;
   double r=0;vector<int> sites;for(int i=0;i<extent(a);++i){
    int y=x;for(int j=0;j<extent(b);++j){sites.push_back(y);r+=logratio(y,planeId,dir);y=c.up[y][b];}x=c.up[x][a];}
   if(r>=0||c.unif()<exp(r))for(int site:sites)n[site][planeId]+=dir;
  }
 }
 void local(){
  // Full cross-section in time; nonuniform site frequency is independent of the field.
  for(int w=wall-2;w<=wall+2;w++)for(int z=-2;z<=2;z++)for(int y=-2;y<=2;y++)
   for(int x=-2;x<=5;x++)for(int t=0;t<c.L;t++)
    site_cubes(t+c.L*((x+c.S)%c.S+c.S*((y+c.S)%c.S+c.S*((z+c.S)%c.S+c.S*w))));
 }
 int inserted(int area)const{return wall*(c.V/c.W)+(area/c.L)*c.L+(area%c.L);}
};
int main(int argc,char**argv){
 if(argc!=10)return 2;
 int lt=stoi(argv[1]),ls=stoi(argv[2]),lw=stoi(argv[3]),rev=stoi(argv[7]),total=3*lt;
 Dual d(lt,ls,lw,stod(argv[4]),stod(argv[5]),stod(argv[6]),stoull(argv[8]));
 ofstream out(argv[9],ios::binary);
 if(rev)for(int j=0;j<total;j++)d.n[d.inserted(j)][d.plane]++;
 for(int j=0;j<24;j++)d.global();
 for(int s=0;s<total;s++){
  int step=rev?total-1-s:s,sign=rev?-1:1,loc=d.inserted(step);
  d.global();
  for(int j=0;j<12;j++)d.local();
  for(int j=0;j<72;j++){
   if(j%24==0)d.global();else d.local();
   double row[]={double(step),d.logratio(loc,d.plane,sign)};
   out.write((char*)row,sizeof(row));
  }
  d.n[loc][d.plane]+=sign;out.flush();
 }
 return out?0:3;
}
