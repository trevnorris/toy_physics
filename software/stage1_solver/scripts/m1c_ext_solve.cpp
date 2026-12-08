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
// Standalone extension. D above is the unchanged M1b/M1c hopping stencil.
// stdin: number-of-modes theta_t theta_x theta_y theta_z; one JSON response per line.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>

using Vec=std::vector<Z>;
using Matrix=std::vector<Vec>;
using Clock=std::chrono::steady_clock;
constexpr int L=8, W=24, plane=L*L*L*L, sites=plane*W, dim=sites*4;
constexpr double pi=3.14159265358979323846;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
void require(bool value,const char* label){if(!value)throw std::runtime_error(label);}
Z cmul(Z a,Z b){return {a.real()*b.real()-a.imag()*b.imag(),a.real()*b.imag()+a.imag()*b.real()};}
Z dot(const Vec& a,const Vec& b){
    double re[4]={},im[4]={};
    for(size_t i=0;i<a.size();++i){
        int j=i%4;
        re[j]+=a[i].real()*b[i].real()+a[i].imag()*b[i].imag();
        im[j]+=a[i].real()*b[i].imag()-a[i].imag()*b[i].real();
    }
    return {re[0]+re[1]+re[2]+re[3],im[0]+im[1]+im[2]+im[3]};
}
double norm(const Vec& a){return std::sqrt(std::max(0.,dot(a,a).real()));}
void axpy(Vec& x,Z alpha,const Vec& y){for(size_t i=0;i<x.size();++i)x[i]+=cmul(alpha,y[i]);}
void scale(Vec& x,double a){for(auto& z:x)z*=a;}
Vec random_vector(std::mt19937_64& rng){
    std::normal_distribution<double> normal;Vec a(dim);
    for(auto& z:a)z={normal(rng),normal(rng)};
    scale(a,1/norm(a));return a;
}
bool orthogonalize(Vec& x,const Matrix& q){
    double before=norm(x),after=0.;
    for(int pass=0;pass<2;++pass){
        for(const auto& v:q)axpy(x,-dot(v,x),v);
        after=norm(x);
        if(pass==0 && after>.707*before)break;
    }
    if(!(after>1e-13*before) || after==0)return false;
    scale(x,1/after);return true;
}

// General complex Hermitian Jacobi rotations on the small Ritz matrix.
struct Ritz { std::vector<double> eig; Matrix columns; };
Ritz diagonalize(Matrix a){
    int n=a.size();Matrix u(n,Vec(n));
    for(int i=0;i<n;++i)u[i][i]=1.;
    for(int sweep=0;;++sweep){
        double peak=0.;
        for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){
            auto z=a[i][j];double r=std::abs(z);peak=std::max(peak,r);
            if(r<1e-15)continue;
            double tau=(a[j][j].real()-a[i][i].real())/(2*r);
            double t=std::copysign(1.,tau)/(std::abs(tau)+std::hypot(1.,tau));
            double c=1/std::hypot(1.,t);Z s=c*t*z/r;
            for(int k=0;k<n;++k){
                if(k!=i && k!=j){
                    Z x=a[k][i],y=a[k][j];
                    a[k][i]=c*x-std::conj(s)*y;a[i][k]=std::conj(a[k][i]);
                    a[k][j]=s*x+c*y;a[j][k]=std::conj(a[k][j]);
                }
                Z x=u[k][i],y=u[k][j];u[k][i]=c*x-std::conj(s)*y;u[k][j]=s*x+c*y;
            }
            a[i][i]=a[i][i].real()-t*r;a[j][j]=a[j][j].real()+t*r;
            a[i][j]=a[j][i]=0.;
        }
        if(peak<3e-15)break;
        require(sweep<120,"dense Hermitian diagonalization did not converge");
    }
    std::vector<int> order(n);std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](int i,int j){return a[i][i].real()<a[j][j].real();});
    Ritz out;
    for(auto j:order){out.eig.push_back(a[j][j].real());Vec col(n);for(int i=0;i<n;++i)col[i]=u[i][j];out.columns.push_back(std::move(col));}
    return out;
}
Vec combine(const Matrix& q,const Vec& weights){
    Vec result(dim);for(size_t i=0;i<q.size();++i)axpy(result,weights[i],q[i]);return result;
}

struct Engine {
    Vec raw,twisted,tmp; DW d; int width; double upper;
    std::mt19937_64 rng{0x6d3163657874ULL}; Matrix warm;
    int calls=0;
    Engine(Vec links,int h,double mass,double outside):raw(std::move(links)),twisted(raw),tmp(dim),
          d(L,W,raw.data()),width(h),upper(std::pow(10+std::max(mass,outside),2)+1){
        for(int w=0;w<W;++w){
            int j=(w+W/2)%W-W/2;
            double z=std::asinh(3.)*std::tan(pi*j/W)/std::tan(pi*h/(2*W));
            double profile=1/(1+std::pow(std::sinh(std::clamp(z,-60.,60.))/3,2));
            std::fill(d.mass.begin()+w*plane,d.mass.begin()+(w+1)*plane,outside-(outside-mass)*profile);
        }
    }
    double set_twist(const std::array<double,4>& theta){
        std::array<Z,5> rot;
        for(int mu=0;mu<5;++mu)rot[mu]=mu==4?Z(1):std::polar(1.,-theta[mu]);
        for(int x=0;x<sites;++x)for(int mu=0;mu<5;++mu)twisted[5*x+mu]=cmul(raw[5*x+mu],rot[mu]);
        for(int x=0;x<sites;++x)for(int mu=0;mu<5;++mu){
            d.f[x][mu]=-.5*std::conj(twisted[5*x+mu]);d.b[x][mu]=-.5*twisted[5*d.dn[x][mu]+mu];}
        double drift=0;
        for(int x=0;x<sites;++x)for(int mu=0;mu<5;++mu)for(int nu=mu+1;nu<5;++nu){
            auto plaquette=[&](const Vec& a){
                return cmul(cmul(a[5*x+mu],a[5*d.up[x][mu]+nu]),
                     std::conj(cmul(a[5*d.up[x][nu]+mu],a[5*x+nu])));};
            drift=std::max(drift,std::abs(plaquette(twisted)-plaquette(raw)));}
        require(drift<1e-13,"plaquette drift");return drift;
    }
    double adjoint(){
        Vec x=random_vector(rng),y=random_vector(rng),dx(dim),dy(dim);
        d.apply(x.data(),dx.data(),1);d.apply(y.data(),dy.data(),-1);
        double err=std::abs(dot(dx,y)-dot(x,dy));require(err<1e-12,"random adjoint check");return err;
    }
    void H(const Vec& x,Vec& y){
        d.apply(x.data(),tmp.data(),1);d.apply(tmp.data(),y.data(),-1);++calls;
    }
    // Build the block Krylov basis of T_degree((upper+cut-2H)/(upper-cut)).
    // Its extremal low-energy subspace is selected by Rayleigh-Ritz on H itself.
    Vec filtered(const Vec& x,const Vec& hx){
        constexpr int degree=8;constexpr double cut=2.;
        const double a=(upper+cut)/(upper-cut), b=-2/(upper-cut);
        Vec p=x,q(dim),r(dim);
        for(int i=0;i<dim;++i)q[i]=a*x[i]+b*hx[i];
        for(int k=2;k<=degree;++k){
            H(q,r);
            for(int i=0;i<dim;++i)r[i]=2*a*q[i]+2*b*r[i]-p[i];
            p.swap(q);q.swap(r);
        }
        return q;
    }
    struct Pair {double sigma,residual;Vec v,u;};
    std::vector<Pair> solve(int want,double tol,double normal_floor){
        calls=0;Matrix q,hq;
        int block=want,extent=want==6?48:36;
        auto append=[&](Vec v){
            if(!orthogonalize(v,q))return false;
            q.push_back(std::move(v));hq.emplace_back(dim);H(q.back(),hq.back());return true;};
        for(const auto& v:warm)append(v);
        // Independent directions guard against branch loss with nearly degenerate warm starts.
        for(int n=0;n<block;++n)append(random_vector(rng));
        for(int cycle=0;;++cycle){
            int cursor=0;
            while(int(q.size())<extent){
                Vec next=filtered(q[cursor],hq[cursor]);
                if(!append(std::move(next)))append(random_vector(rng));
                ++cursor;
            }
            Matrix proj(q.size(),Vec(q.size()));
            for(size_t j=0;j<q.size();++j){
                for(size_t i=0;i<j;++i){proj[i][j]=dot(q[i],hq[j]);proj[j][i]=std::conj(proj[i][j]);}
                proj[j][j]=dot(q[j],hq[j]).real();
            }
            Ritz eig=diagonalize(std::move(proj));Matrix retained;
            std::vector<Pair> pairs;bool complete=true;
            int keep=want+4;
            for(int j=0;j<keep;++j){
                Vec v=combine(q,eig.columns[j]);scale(v,1/norm(v));
                if(j<want){
                    Vec u(dim),res(dim);d.apply(v.data(),u.data(),1);
                    double sigma=norm(u);require(sigma>0 && std::isfinite(sigma),"zero or invalid singular value");
                    scale(u,1/sigma);d.apply(u.data(),res.data(),-1);axpy(res,-sigma,v);
                    double err=norm(res);
                    complete &= (err<=tol*std::max(sigma,1e-4)) || (sigma*err<=normal_floor);
                    pairs.push_back({sigma,err,v,std::move(u)});
                }
                retained.push_back(std::move(v));
            }
            if(complete){
                warm=std::move(retained);
                std::sort(pairs.begin(),pairs.end(),[](const Pair& a,const Pair& b){return a.sigma<b.sigma;});
                return pairs;
            }
            if(cycle%100==0)std::cerr<<"restart "<<cycle<<" normal products "<<calls<<" sigma "<<pairs[0].sigma<<" residual "<<pairs[0].residual<<"\n";
            // A backwards-error stall is a numerical failure, never a time cutoff.
            require(cycle<3000,"Ritz subspace did not converge in 3000 restarts");
            q.clear();hq.clear();
            for(auto& v:retained)append(std::move(v));
        }
    }
};
void array(std::ostream& o,const std::array<double,W>& values){
    o<<"[";for(size_t i=0;i<values.size();++i){if(i)o<<",";o<<values[i];}o<<"]";
}
void profile(std::ostream& o,const Vec& vec,int h){
    std::array<double,W> p{},g{};double weights[2]={},chir[2]={};
    for(int j=0;j<W;++j){
        for(int x=0;x<plane;++x)for(int s=0;s<4;++s){
            double w=std::norm(vec[4*(j*plane+x)+s]);p[j]+=w;g[j]+=(s<2?1:-1)*w;}
        int pos=(j+W/2)%W-W/2;
        for(int k=0;k<2;++k)if(std::abs(pos-(k?1:-1)*h/2)<=1){weights[k]+=p[j];chir[k]+=g[j];}
    }
    const char* side=weights[0]>=.05&&weights[1]<.05?"left":
                     weights[1]>=.05&&weights[0]<.05?"right":"delocalized";
    o<<"{\"p\":";array(o,p);o<<",\"g\":";array(o,g);
    o<<",\"center\":"<<p[0]<<",\"exterior\":"<<p[12]<<",\"dominant_wall\":\""<<side<<"\",\"window_weights\":["<<weights[0]<<","<<weights[1]<<"],\"chirality\":[";
    for(int k=0;k<2;++k){if(k)o<<",";if(weights[k]>=.05)o<<chir[k]/weights[k];else o<<"null";}o<<"]}";
}
int main(int argc,char** argv){
    try{
        double default_tol=2.95e-6;
        std::vector<std::string> args;
        for(int i=1;i<argc;++i){
            if(std::string(argv[i])=="--tol"){
                require(++i<argc,"missing --tol value");default_tol=std::stod(argv[i]);
            }else args.emplace_back(argv[i]);
        }
        require(args.size()==4 && std::isfinite(default_tol) && default_tol>0,
                "usage: solve [--tol TOL] LINKS|flat H M_IN M_OUT");
        int h=std::stoi(args[1]);require(h==4||h==6||h==8,"invalid H");
        Vec links(5*sites,Z(1));
        if(args[0]!="flat"){
            std::uint16_t little=1;require(*reinterpret_cast<unsigned char*>(&little)==1 && sizeof(Z)==16,"expected little-endian complex128");
            std::ifstream f(args[0],std::ios::binary);
            require(bool(f.read(reinterpret_cast<char*>(links.data()),links.size()*sizeof(Z))) && f.peek()==EOF,"input size");
            for(auto z:links)require(std::abs(std::abs(z)-1)<1e-10,"invalid gauge link");
        }
        Engine engine(std::move(links),h,std::stod(args[2]),std::stod(args[3]));
        std::string line;std::cout<<std::setprecision(17);
        while(std::getline(std::cin,line)){
            std::istringstream query(line);int k;
            require(bool(query>>k) && (k==2||k==6),"mode count");std::array<double,4> t{};
            for(auto& x:t)require(bool(query>>x)&&std::isfinite(x),"bad theta");
            double tol=default_tol;std::string option;
            if(query>>option){
                require(option=="--tol" && bool(query>>tol) && !(query>>option),"invalid per-query --tol");
            }
            require(std::isfinite(tol) && tol>0,"invalid tolerance");
            const double normal_floor=tol==1e-4 ? 1e-11 : 1e-12;
            auto start=Clock::now();double drift=engine.set_twist(t),adj=engine.adjoint();
            auto pairs=engine.solve(k,tol,normal_floor);double secs=elapsed(start);
            std::cout<<"{\"tol\":"<<tol<<",\"normal_floor\":"<<normal_floor<<",\"wall_sec\":"<<secs<<",\"n_matvecs\":"<<engine.calls<<",\"plaquette_drift\":"<<drift<<",\"adjoint_error\":"<<adj<<",\"modes\":[";
            for(int j=0;j<k;++j){
                const auto& p=pairs[j];if(j)std::cout<<",";
                std::cout<<"{\"sigma\":"<<p.sigma<<",\"left_residual\":"<<p.residual<<",\"rel_residual\":"<<p.residual/p.sigma
                    <<",\"normal_residual\":"<<p.sigma*p.residual<<",\"n_matvecs\":"<<engine.calls<<",\"wall_sec\":"<<secs<<",\"v\":";profile(std::cout,p.v,h);
                std::cout<<",\"u\":";profile(std::cout,p.u,h);std::cout<<"}";}
            std::cout<<"]}"<<std::endl;
        }
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
