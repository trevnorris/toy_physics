"""Symbolic checks from quadratic kernels, static first integrals and source energies."""
import json
import sympy as s
from m1d_wall import OUT

records={}
def compare(name, left, right):
    residual=s.simplify(s.expand_trig(left-right))
    if residual!=0:
        raise ArithmeticError(f"{name}: {residual}")
    records[name]=dict(derived=str(left),reference=str(right),residual=str(residual))


def main():
    x,k,M,mu,nu,v,P,K,g,V,e,b,G,T,q,R,p,h,t = s.symbols(
        "x k M mu nu v P K g V e b G T q R p h t",positive=True)
    z,w,r,n,eps,u,dot,nn,ss,ww=s.symbols("z w r n eps u dot nn ss ww",real=True)
    W=(1-s.cos(t/2))/2
    static=P*(r*r+g*W)*mu**2/2-P*g*W*nu**2/2-V*(r*r-v*v)**2/4
    compare("radial_saddle",s.diff(static,r).subs(r,s.sqrt(v*v+P*mu**2/V)),0)
    compare("radial_mass",(-s.diff(static,r,2)/P).subs(r,s.sqrt(v*v+P*mu**2/V)),2*V*v*v/P+2*mu**2)
    compare("bias",s.diff(-static,t),P*g*(nu**2-mu**2)*s.sin(t/2)/8)
    compare("interior_curvature",s.diff(1-s.cos(t)+e*(1-s.cos(t/2)),t,2).subs(t,2*s.pi),1-e/4)
    portal=P*g*W*((mu+w)**2-n*n-nu**2)/2
    compare("phase_vertex",s.diff(portal,w).subs(w,0),P*g*W*mu)
    compare("quadratic_vertex",s.diff(portal,w,2),P*g*W)
    compare("kinetic_mixing",s.diff(portal,t,w).subs(w,0),P*g*mu*s.sin(t/2)/4)
    compare("impedance",(1-(v*v+g)/v**2)/(1+(v*v+g)/v**2),-g/(2*v*v+g))
    D=(x-k-M**2)*(x-k)-4*mu**2*x/(1+z)
    c2=s.solve(s.diff(D.subs(x,u*k),k).subs(k,0),u)[0]
    compare("slab_sound",c2,M**2/(M**2+4*mu**2/(1+z)))
    compare("bulk_sound",c2.subs({z:0,M**2:b+2*mu**2}),(b+2*mu**2)/(b+6*mu**2))
    for label,val,exp in (("half",s.Rational(1,2),s.Rational(5,7)),("one",1,s.Rational(1,2))):
        compare("sound_"+label,c2.subs({z:0,M**2:2+2*val**2,mu:val},simultaneous=True),exp)
    compare("radial_pole",D.subs(k,0).subs(x,M**2+4*mu**2/(1+z)),0)
    compare("static_phase",s.limit(x*(x-k-M**2)/D,x,0),0)
    compare("static_density",((x-k)/D).subs(x,0),-1/(k+M**2))
    compare("moving_green",s.diff(r**-2,r,2),6/r**4)
    compare("two_phonon_power",s.integrate((R*R+t*t)**-5,(t,0,s.oo))*2,35*s.pi/(128*R**9))
    compare("Cherenkov_angle",s.solve(u*k*r-x*k,r)[0],x/u)
    compare("phase_space_factor",((b*b-(k+q)**2)*(b*b-(k-q)**2)).expand(),
            (b*b-k*k-q*q)**2-4*k*k*q*q)
    compare("width_jacobian",abs(s.Matrix([(k+q)/2,(k-q)/2]).jacobian([k,q]).det()),s.Rational(1,2))
    compare("width_coefficient",1/(32*s.pi)*1/(2*s.pi)**2*s.Rational(1,4)*s.pi/4,1/(2048*s.pi**2))
    compare("width_flat_overlap",s.integrate(s.cos(t)**6,(t,-s.pi/2,s.pi/2)),5*s.pi/16)
    compare("Gauss",4*s.pi*R**2*T*s.diff(q/(4*s.pi*T*R),R),-q)
    compare("Neumann",s.diff(T*(n-g)*h,h),T*(n-g))
    compare("scalar_exchange",(T*h*h/2-q*h).subs(h,q/T),-q*q/(2*T))
    compare("hedgehog",s.integrate(4*s.pi*r**2*T/r**2,(r,0,R)),4*s.pi*T*R)
    compare("KK_eating",s.expand((h+n-(w+n))**2),(h-w)**2)
    compare("real_momentum",s.diff(h**2,h)/2,h)
    f=s.Function("f")(w,t)
    compare("phase_curl",s.diff(f,t,w)-s.diff(f,w,t),0)
    compare("circle_flux",s.exp(s.I*k*h).subs(k,0)-s.exp(-s.I*k*h).subs(k,0),0)
    compare("face_kinetics",((p+k/2)**2+(p-k/2)**2)/2,p*p+k*k/4)
    compare("Yukawa_force",-s.diff(s.exp(-M*R)/R,R),(1+M*R)*s.exp(-M*R)/R**2)
    compare("BPS",q*q/(T*G*q*q)*(T*G),1)
    compare("KK_drift",s.diff(s.log(R**-3),R),-3/R)
    # Fourier transform of 1/k^4 is -r/(8pi). Minus Hessian gives the retardation tensor.
    compare("retardation_tensor",s.diff(s.sqrt(x*x+p*p),p,2).subs(p,0),1/x)
    sc=ss*(1-(v*v+u*u)/2+(dot-nn)/2)
    ve=q*(-1+(dot+nn)/2)
    for name,expr,expect in (("static",-1*(sc+ve).subs({v:0,u:0,dot:0,nn:0}),q-ss),
                              ("dot",2*s.diff(sc+ve,dot),q+ss),("nn",2*s.diff(sc+ve,nn),q-ss),
                              ("self",s.diff(sc,v,2),-ss)):
        compare("Darwin_"+name,expr,expect)
    compare("magnetic_average",(2*s.diff(sc+ve,dot)+2*s.diff(sc+ve,nn))/2,q)
    compare("S1_mismatch",q/(q-R*q)-1,R/(1-R))
    # Unit BI scale, electric displacement x.
    ham=s.sqrt(1+x*x)-1
    compare("BI_constitutive",s.diff(ham,x),x/s.sqrt(1+x*x))
    integrand=s.sqrt(R**4+b**4)-R**2
    compare("BI_radial",R**2*ham.subs(x,b**2/R**2),integrand)
    compare("BI_virial",3*integrand-s.diff(R*integrand,R),2*b**4/s.sqrt(R**4+b**4))
    compare("BI_convex",-s.diff(integrand,R),2*R*(1-R**2/s.sqrt(R**4+b**4)))
    for j in (1,2,3):
        force=s.diff(q/R+g*R**j,R)
        compare("grow_"+str(j),force.subs(q,j*g*R**(j+1)),0)
        compare("curvature_"+str(j),s.diff(force,R).subs(q,j*g*R**(j+1)),j*(j+1)*g*R**(j-2))
    # y=-cot(theta/4); sin(theta/4)^2=1/(1+y^2).
    U=8*w*w/(1+w*w)**2+2*e/(1+w*w)
    compare("DSG_first_integral",U*(1+w*w)**2/8,(1+e/4)*w*w+e/4)
    compare("peak_condition",s.factor(s.diff(U,w)/w).subs(w**2,(4-e)/(4+e)),0)
    primitive=4*w*s.sqrt(4*w*w+e)+2*e*s.asinh(2*w/s.sqrt(e))
    compare("tension_integrand",s.diff(primitive,w),8*s.sqrt(4*w*w+e))
    compare("tension",primitive.subs(w,1)-primitive.subs(w,-1),8*s.sqrt(4+e)+4*e*s.asinh(2/s.sqrt(e)))
    compare("asymptotic_offset",2*s.log(1+s.sqrt(2)),2*s.log(s.cot(s.pi/8)))
    compare("zero_mode",s.diff(s.diff(f,w,2)-s.sin(f)-e*s.sin(f/2)/2,w),
            s.diff(f,w,3)-(s.cos(f)+e*s.cos(f/2)/4)*s.diff(f,w))
    compare("stiffness",s.diff((2*(U+p))**(-s.Rational(1,2)),p),-(2*(U+p))**(-s.Rational(3,2)))
    compare("PN_gap",s.diff(b*(1-s.cos(2*s.pi*x/h))/2,x,2).subs(x,0)/T,2*s.pi**2*b/(h*h*T))
    compare("dielectric_force",-s.diff(q*q/(2*f),w),q*q*s.diff(f,w)/(2*f*f))
    compare("radion_strength",(q/s.sqrt(T))*(b/s.sqrt(T))/(4*s.pi*G),q*b/(4*s.pi*G*T))
    compare("bag_ratio",p**5/(2*e*K*M*M),p**5/(2*e*(K*M*M)))
    compare("Villain_map",s.exp(-1/(2*(-1/(2*s.log(x))))),x)
    compare("PPN_V",((7+u-w)/2).subs({u:-8,w:-1}),0)
    compare("PPN_W",((1+w)/2).subs(w,-1),0)
    compare("PV_spatial",s.diff(1+2*x,x)/2,1)
    compare("PV_beta_exp",s.diff(-s.exp(-2*x),x,2).subs(x,0)/(-4),1)
    compare("embedding",s.diff(1+(x*p)**2,x).subs(x,0),0)
    wave=s.Matrix([0,0,k])
    disp=s.Matrix([u,v,h])
    Ptt=s.diag(1,1,0)
    strain=wave*disp.T+disp*wave.T
    tt=Ptt*strain*Ptt-Ptt*s.trace(Ptt*strain)/2
    compare("elastic_TT",sum(tt),0)
    compare("local_alpha",s.diff((1+x)/(1+z*x),x).subs(x,0),1-z)
    a00,a01,a10,a11=s.symbols("a00 a01 a10 a11",real=True)
    a=s.Matrix([[a00,a01],[a10,a11]])
    y=s.diag(a,a.T)
    spin=s.Matrix([[0,1],[1,0]])
    gamma=s.kronecker_product(spin,s.eye(2))
    d=y+s.I*k*gamma
    compare("Wilson_block",sum(s.expand_complex(j)*s.conjugate(s.expand_complex(j)) for j in d.H*d-y.H*y-k*k*s.eye(4)),0)
    compare("twist",s.trigsimp((s.sin(t+p)**2+s.sin(t-p)**2-2*s.sin(t)**2)/2),s.cos(2*t)*s.sin(p)**2)
    for name,expr,A in (("singular",s.sin(p),-s.Rational(1,6)),("fermi_transfer",s.asinh(s.sin(p)),-s.Rational(1,3)),
                        ("photon_H",2*s.sin(p/2),-s.Rational(1,24)),("photon_E",2*s.asinh(s.sin(p/2)),-s.Rational(1,12))):
        compare(name,s.series(expr,p,0,5).removeO(),p+A*p**3)
    compare("SO4_sine",s.series(2*s.sin(p/s.sqrt(2))**2-s.sin(p)**2,p,0,6).removeO(),p**4/6)
    compare("SO4_Wilson",s.series(2*(1-s.cos(p/s.sqrt(2)))-(1-s.cos(p)),p,0,6).removeO(),p**4/48)
    (OUT/"sympy.json").write_text(json.dumps(records,indent=2)+"\n")


if __name__=="__main__":
    main()
