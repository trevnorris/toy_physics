// Infinite homogeneous BZ by tensor midpoint quadrature with permutation reduction.
// Each tuple represents all permutations and reflections. Curvature is averaged over i != j.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>
struct Sum {
    long double freeEnergy=0, freeDerivative=0, beta=0;
};
const std::array<double,8> masses={{-.4,-.2,-.1,-.05,.1,.15,.2,.4}};
struct Cubature {
    int n;
    std::vector<double> cosines;
    std::array<int,5> index{};
    std::array<Sum,8> result{};
    long double scalarCheck=0;
    explicit Cubature(int count):n(count) {
        for(int i=0;i<n;++i) cosines.push_back(std::cos(std::acos(-1.)*(i+.5)/n));
    }
    void add() {
        double w=0,ss=0,cc=0,sc=0,scc=0,s4=0;
        double co[5],sq[5],sn[5];
        int mult=120,run=0;
        for(int i=0;i<5;++i){
            run=(i>0&&index[i]==index[i-1])?run+1:1; mult/=run;
            co[i]=cosines[index[i]]; sq[i]=1-co[i]*co[i];sn[i]=std::sqrt(sq[i]);
            w+=1-co[i];ss+=sq[i];cc+=co[i]*co[i];sc+=sq[i]*co[i];scc+=sq[i]*co[i]*co[i];s4+=sq[i]*sq[i];
        }
        const double sh=2*w+.01;
        scalarCheck+=mult*8.*(ss*ss-s4)/(20.*sh*sh*sh*sh);
        for(unsigned m=0;m<masses.size();++m) {
            const double b=w+masses[m], ker=b*b+ss, inv=1/ker, inv2=inv*inv;
            auto &z=result[m];
            z.freeEnergy+=mult*(-2*std::log(ker));
            z.freeDerivative+=mult*(-4*b*inv);
            double tr=0;
            for(int i=0;i<5;++i) {
                double c=co[i],s=sn[i], q=sq[i], d=2*s*(b+c)*inv2;
                double a=s*inv-b*d;
                double bSquared=c*c*inv2-2*c*inv*s*d+ss*d*d;
                tr+=a*a*(4-2*(cc-c*c))-4*bSquared
                   -4*a*d*(sc-q*c)+2*d*d*(scc-q*c*c);
            }
            z.beta+=mult*(-tr/10.);
        }
    }
    void visit(int depth,int start) {
        if(depth==5){add();return;}
        for(int i=start;i<n;++i){index[depth]=i;visit(depth+1,i);}
    }
};
int main() {
    std::cout<<"nodes,mass,free_energy,dF_dm,beta,scalar_beta_m01\n"<<std::setprecision(16);
    for(int n:{12,24,40,56}) {
        Cubature grid(n);grid.visit(0,0);
        const long double norm=std::pow((long double)n,5);
        for(unsigned i=0;i<masses.size();++i){
            const auto &s=grid.result[i];
            std::cout<<n<<','<<masses[i]<<','<<s.freeEnergy/norm<<','<<s.freeDerivative/norm
              <<','<<s.beta/norm<<','<<grid.scalarCheck/norm<<'\n';
        }
    }
}
