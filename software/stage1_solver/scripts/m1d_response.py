"""Supplemental identities for wall response, core stabilization and metric observables."""
import json
import sympy as s
from m1d_wall import OUT
from m1d_sympy import compare, records


def main():
    y,e,r,k,m,v,b,t,g,q,T,h,a,c,p,n=s.symbols("y e r k m v b t g q T h a c p n",positive=True)
    x,u,mu,nu=s.symbols("x u mu nu",real=True)
    kapp=1+e/4
    dy2=kapp*y*y+e/4
    theta=2*s.pi+4*s.atan(y)
    lhs=s.diff(theta,y,2)*dy2+s.diff(theta,y)*kapp*y
    compare("profile_Euler",lhs,s.sin(theta)+e*s.sin(theta/2)/2)
    compare("W_level",s.sin(theta/4)**2,1/(1+y*y))
    vel2=s.diff(theta,y)**2*dy2
    l=s.factor(s.diff(vel2,y)*s.sqrt(dy2)/(2*vel2))
    compare("partner",s.factor(l*l-s.diff(l,y)*s.sqrt(dy2)),kapp-2/((1+(4+e)*y*y/e)*(1+y*y)))
    width=2*s.asinh(s.sqrt((4+e)/e))/s.sqrt(kapp)
    compare("width_asymptote",s.limit(width.rewrite(s.log)-s.log(16/e),e,0),0)
    compare("Cherenkov_equal_speed",(t-q)**2-(t*v-q)**2-t*t+(t*v)**2,2*t*q*(v-1))
    lag=-c*T*x*x/2-g*c*mu*b*v*x
    compare("branon_inertia",lag.subs(x,s.solve(s.diff(lag,x),x)[0]),c*g*g*mu**2*b*b*v*v/(2*T))
    kernel=s.Matrix([[x-k-m,2*s.I*mu*t],[-2*s.I*mu*t,(1+g)*(x-k)]])
    compare("Schur_phase",kernel.det().subs(t*t,x)/(x-k-m),(1+g)*(x-k)-4*mu*mu*x/(x-k-m))
    compare("SME_order",s.diff((g*mu*b*t)**2,t,2)/2,g*g*mu**2*b*b)
    compare("moving_tensor",s.diff(r**-2,r,2)-s.diff(r**-2,r)/r,8/r**4)
    normal=s.Matrix([0,0,1])
    compare("hedgehog_gradient",s.trace((s.eye(3)-normal*normal.T)**2)/r**2,2/r**2)
    compare("tube_tension",(T+q*q)*(1+x*x)-(s.sqrt(T)+q*x)**2,(s.sqrt(T)*x-q)**2)
    compare("endpoint_require",(t*t/(c*k*g*q*q)).subs(t,b/a**2),b*b/(a**4*c*k*g*q*q))
    compare("BI_integral",s.expand_func(s.beta(s.Rational(1,4),s.Rational(1,4))).rewrite(s.gamma)/6,
            s.gamma(s.Rational(1,4))**2/(6*s.sqrt(s.pi)))
    compare("core_curvature",s.diff(q/r+b*r**n,r,2)-s.diff(s.sqrt(r**4+1)-r**2,r),
            2*q/r**3+n*(n-1)*b*r**(n-2)+2*r*(1-r*r/s.sqrt(r**4+1)))
    compare("PPN_pair",((7+u-v)+(1+v))/4,2+u/4)
    compare("PV_truncation",s.series(-1/(1+2*u),u,0,3).coeff(u,2)/(-2),2)
    d1,d2=[s.Function(label)(x,y) for label in ("f","g")]
    compare("elastic_Riemann",s.diff(d1,x,y,y)+s.diff(d2,y,x,x)-s.diff(s.diff(d1,y)+s.diff(d2,x),x,y),0)
    F=s.Function("F")(h)
    compare("mass_sensitivity",s.diff(s.log(s.exp(-k*h)*F**-e),h),-k-e*s.diff(F,h)/F)
    compare("gravitational_Yukawa",(m*u)*(b*v)/(4*s.pi*T)/(g*m*b),u*v/(4*s.pi*T*g))
    j=s.symbols("j",integer=True,positive=True)
    compare("brane_source_projector",s.integrate(s.cos(2*s.pi*j*x/a),(x,0,a)),0)
    compare("L1_homotopy",((1-u)*x).subs(u,1),0)
    compare("dual_volume_index",s.Rational(5-2)+2,5)
    compare("species_intercepts",sum((s.limit(f/p,p,0)-1)**2 for f in
            (s.sin(p),s.asinh(s.sin(p)),2*s.sin(p/2),2*s.asinh(s.sin(p/2)))),0)
    (OUT/"response_sympy.json").write_text(json.dumps(records,indent=2)+"\n")


if __name__=="__main__":
    main()
