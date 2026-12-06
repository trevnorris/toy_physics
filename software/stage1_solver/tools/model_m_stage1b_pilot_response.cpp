// Independent Wilson response. Evaluate the link bubble at finite momentum,
// analytically perform the fifth angular integral using Bessel Laplace moments,
// then integrate four momenta and the Feynman parameter. Moment p1 shifts by q.
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>

// Four Gauss-Legendre points are sufficient for the smooth Feynman parameter;
// eight-point refinement is selected with the larger four-dimensional grid.
#include <vector>
std::vector<std::array<double,2>> quadrature(int n){
    std::vector<std::array<double,2>> r;
    for(int i=0;i<n;++i) {
        double x=std::cos(std::acos(-1.)*(i+.75)/(n+.5)),dx,p=0,dp=0;
        do{
            double a=1,b=x;
            for(int l=2;l<=n;++l){double c=((2*l-1)*x*b-(l-1)*a)/l;a=b;b=c;}
            p=b;dp=n*(a-x*b)/(1-x*x);dx=p/dp;x-=dx;
        }while(std::abs(dx)>3e-15);
        r.push_back({(1+x)/2,1/((1-x*x)*dp*dp)});
    }
    return r;
}
struct Means {long double bubble=0,contact=0;};
Means correlate(int n,double mass,double q,const std::vector<std::array<double,2>>& gauss){
    std::vector<double> c(n),s(n);
    for(int i=0;i<n;++i){double x=std::acos(-1.)*(i+.5)/n;c[i]=std::cos(x);s[i]=std::sin(x);}
    Means result;
    for(int i=0;i<n;++i)for(int sign:{-1,1}){
        double cs=c[i]*std::cos(q)-sign*s[i]*std::sin(q);
        double sn=sign*s[i]*std::cos(q)+c[i]*std::sin(q);
        for(int j=0;j<n;++j)for(int k=0;k<n;++k)for(int l=0;l<=k;++l){
            double weight=(l==k?1:2),v=s[j],e=c[j],base=5+mass-c[j]-c[k]-c[l];
            double b=base-c[i],bp=base-cs,rest=v*v+s[k]*s[k]+s[l]*s[l];
            double A=b*b+1+rest+s[i]*s[i],Ap=bp*bp+1+rest+sn*sn;
            double B=2*b,Bp=2*bp, d=std::sqrt((A-B)*(A+B));
            // Coefficients in z=cos(p5) of Tr[(D^-1)V(D'^-1)V]/4
            // after multiplication by the two squared symbols.
            double v2=v*v,e2=e*e;
            double c0=b*bp*(v2-e2)-(rest+sign*s[i]*sn+1)+2*v2*e2+2*v2*e*(b+bp);
            double c1=-(b+bp)*(v2-e2)-4*v2*e, c2=v2-e2+1;
            double val=0;
            for(auto pt:gauss){
                double u=pt[0],a=A+u*(Ap-A),bb=B+u*(Bp-B);
                double del=std::sqrt((a-bb)*(a+bb)), id=1/del, id3=id*id*id;
                double j0=a*id3,j1=bb*id3,j2=(a*a*j0-2*a*id+1)/(bb*bb);
                val+=pt[1]*(c0*j0+c1*j1+c2*j2);
            }
            result.bubble+=weight*4*val;
            result.contact+=weight*4*((b*e-v2)/d-e*(A/d-1)/B);
        }
    }
    double norm=2*std::pow(n,4);result.bubble/=norm;result.contact/=norm;return result;
}
int main(){
    std::cout<<std::setprecision(16)<<"nodes,gauss,mass,q,bubble,contact,beta_subtracted\n";
    for(int n:{16,32}){
        auto pts=quadrature(n==16?4:8);
        for(double m:{-.2,-.1,.1,.2}){
            auto zero=correlate(n,m,0,pts);
            for(double q:{0.,.08,.04,.02}){
                auto v=q==0?zero:correlate(n,m,q,pts);
                double qhat=2*std::sin(q/2);
                std::cout<<n<<','<<pts.size()<<','<<m<<','<<q<<','<<v.bubble<<','<<v.contact<<','
                  <<(q==0?0:(v.bubble-zero.bubble)/(qhat*qhat))<<'\n';
            }
        }
    }
}
