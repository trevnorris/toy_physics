// Elementwise Chebyshev-Lobatto collocation, inward from a decaying tail.
// Compile with GNU C++ and libquadmath. No file output other than stdout.
#include <quadmath.h>
#include <algorithm>
#include <cstdio>
#include <cmath>
#include <stdexcept>
#include <vector>
using real = __float128;
using Vec = std::vector<real>;
using Mat = std::vector<Vec>;

struct Element { Vec potential; };
struct Collocation {
    int order, cells;
    real k, a2, h, rootResidual = 0, profileResidual = 0, zeroResidual = 0;
    Mat d, dd;
    std::vector<Element> slab;
    Collocation(real e, int n, int count, real outer) :
        order(n), cells(count), k(sqrtq(1+e/4)), a2(e/(4+e)), h(outer/k/count),
        d(n+1,Vec(n+1)), dd(n+1,Vec(n+1)) {
        // Node zero is the right endpoint, the initial point of each element.
        Vec x(n+1), wt(n+1,1);
        for(int i=0;i<=n;++i) {
            x[i]=cosq(acosq(-1.Q)*i/n);
            wt[i]=(i%2 ? -1.Q:1.Q)*(i==0||i==n ? .5Q:1.Q);
        }
        for(int i=0;i<=n;++i) for(int j=0;j<=n;++j) if(i!=j) {
            d[i][j]=2/h*wt[j]/wt[i]/(x[i]-x[j]); d[i][i]-=d[i][j];
        }
        for(int i=0;i<=n;++i) for(int j=0;j<=n;++j)
            for(int r=0;r<=n;++r) dd[i][j]+=d[i][r]*d[r][j];
        for(int b=count-1;b>=0;--b) {
            Element el{Vec(n+1)};
            Vec theta(n+1), tangent(n+1);
            for(int i=0;i<=n;++i) {
                real w=(b+(1+x[i])/2)*h, sh=sinhq(k*w), ch=coshq(k*w);
                el.potential[i]=k*k-2/(ch*ch*(1+a2*sh*sh));
                theta[i]=2*acosq(-1.Q)+4*atanq(sqrtq(a2)*sh);
                tangent[i]=4*k*sqrtq(a2)*ch/(1+a2*sh*sh);
            }
            for(int i=1;i<n;++i) {
                real ddt=0, ddh=0;
                for(int j=0;j<=n;++j) {ddt+=dd[i][j]*theta[j]; ddh+=dd[i][j]*tangent[j];}
                profileResidual=fmaxq(profileResidual,fabsq(ddt-sinq(theta[i])-e/2*sinq(theta[i]/2)));
                zeroResidual=fmaxq(zeroResidual,fabsq(ddh-(cosq(theta[i])+e/4*cosq(theta[i]/2))*tangent[i]));
            }
            slab.push_back(el);
        }
    }
    real mismatch(real energy) const {
        const int n=order;
        real slope=-sqrtq(k*k-energy);
        for(const Element &el:slab) {
            Mat a(n+1,Vec(n+2)); a[0][0]=1; a[0][n+1]=1;
            std::copy(d[0].begin(),d[0].end(),a[n].begin()); a[n][n+1]=slope;
            for(int i=1;i<n;++i) {
                std::copy(dd[i].begin(),dd[i].end(),a[i].begin());
                a[i][i]+=energy-el.potential[i];
            }
            for(int j=0;j<=n;++j) {
                int p=j;
                for(int i=j+1;i<=n;++i) if(fabsq(a[i][j])>fabsq(a[p][j])) p=i;
                std::swap(a[p],a[j]);
                for(int i=j+1;i<=n;++i) {
                    real v=a[i][j]/a[j][j];
                    for(int r=j+1;r<=n+1;++r) a[i][r]-=v*a[j][r];
                }
            }
            Vec y(n+1);
            for(int i=n;i>=0;--i) {
                real rhs=a[i][n+1];
                for(int j=i+1;j<=n;++j) rhs-=a[i][j]*y[j];
                y[i]=rhs/a[i][i];
            }
            real derivative=0;
            for(int j=0;j<=n;++j) derivative+=d[n][j]*y[j];
            slope=derivative/y[n];
        }
        return slope;
    }
    real eigen(real seed) {
        real a=seed, b=a+1e-7Q, fa=mismatch(a), fb=mismatch(b);
        for(int j=0;j<16;++j) {
            if(fabsq(fb)<1e-29Q) break;
            real c=b-fb*(b-a)/(fb-fa);
            if(fabsq(c-b)<1e-28Q) break;
            a=b;fa=fb;b=c;fb=mismatch(b);
        }
        if(!finiteq(b)||fabsq(fb)>1e-23Q||b<=0||b>=k*k)
            throw std::runtime_error("even bound state did not converge");
        rootResidual=fb;
        return b;
    }
};
void number(real v) { char buf[96]; quadmath_snprintf(buf,sizeof buf,"%.30Qg",v); std::printf("\t%s",buf); }
int main(int argc,char **argv) {
    if(argc!=3) return 2;
    real e=strtoflt128(argv[1],nullptr), seed=strtoflt128(argv[2],nullptr);
    for(int level=0;level<2;++level) {
        int n=level?20:14, cells=level?80:50, reach=level?40:32;
        Collocation op(e,n,cells,reach);
        real eigen=op.eigen(seed);
        std::printf("%s\t%d\t%d\t%d",argv[1],n,cells,reach);
        number(eigen);number(sqrtq(eigen));number(op.rootResidual);
        number(op.profileResidual);number(op.zeroResidual);std::puts("");
    }
}
