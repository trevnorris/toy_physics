"""Symbolic reduction of angular, heat, static and confinement integrals."""
from itertools import combinations_with_replacement
import sympy as S
from common import ROOT,guard,write
def main():
    guard()
    v,u,f,xi,z,A,h,cw,cr,ns,nd,nv=S.symbols("v u f xi z A h cw cr ns nd nv")
    q=S.Rational
    out={}
    def emit(k,val): out[k]=str(S.factor(val))
    weights=[v**4/24,(xi-q(1,4))**2/2+(xi-q(1,4))*v**2/4+5*v**4/288,v**2/4-v**4/6,v**2/24-5*v**4/72,q(1,4)-v**2/2+v**4/12,-q(1,48)+v**2/24+5*v**4/144]
    moments=[f]
    for l in (1,2): moments.append(2*(1-(2*l-1)*moments[-1])/u)
    factors=[sum(p.expand().coeff(v,2*l)*moments[l] for l in range(3)) for p in weights]
    c=[S.integrate(p,(v,0,1)) for p in weights]
    for i,(p,b) in enumerate(zip(factors,c)):
        emit("angular"+str(i),p);emit("infrared"+str(i),b)
    x=S.symbols("x",positive=True)
    ein={}
    for n in (2,3):
        coeff=[(-1)**j*S.binomial(n,j) for j in range(n+1)]
        # Mellin continuation at -1 and -2; the gamma pole contributes (-1)^p/p!.
        ein[n]=sum(coeff[j]*j*S.log(j) for j in range(1,n+1))
        emit("ein"+str(n),ein[n])
        emit("moment2_"+str(n),sum(cj*j*j for j,cj in enumerate(coeff)))
        emit("small"+str(n),S.limit((1-S.exp(-x))**n/x**n,x,0))
        for s,d,g in ((5,0,1),(4,1,1),(10,1,1)):
            ah=ein[n]*(q(s,6)+(q(d,3)-q(2*g,3))/400)
            emit(f"gravity_{s}_{n}",2*S.pi/ah) # squared Planck-unit cutoff
        # One Dirac and one Maxwell share a cutoff of Lambda_grav / 20.
        response = ein[n]*(ns/6 + (q(1,3)-q(2,3))*q(1,20)**2)
        scale_squared = 2*S.pi/response
        for count in (20,50,100):
            emit(f"species_scale_{count}_{n}", S.sqrt(scale_squared.subs(ns,count)))
        crossing = S.solve(scale_squared-1, ns)[0]
        emit(f"species_crossing_{n}",crossing)
        emit(f"species_first_{n}",S.floor(crossing)+1)
    raw=sum((-1)**j*S.binomial(3,j)*j*j*S.log(j) for j in range(1,4))
    emit("vacuum_log",raw);emit("vacuum_integral",-raw/2)
    y=S.symbols("y")
    unknown=S.symbols("b1:4")
    masses=[0,2,4,6];weightsPV=[1,*unknown]
    rules=S.solve([sum(a*m**p for a,m in zip(weightsPV,masses)) for p in range(3)],unknown)
    pv=sum(a*y**m for a,m in zip(weightsPV,masses)).subs(rules)
    emit("pv_rescaling",pv-(1-y**2)**3)
    emit("fault_pv_scale",pv-(1-y)**3)
    # Density at the upper cut: Im H/(pi*s*|H|²), keeping the coefficient of s.
    radius=S.symbols("r",positive=True)
    density=[h*cw/(A/2)**2,6*h*cr/A**2]
    spectral=[d*S.integrate(2*x*S.exp(-radius*x),(x,0,S.oo)) for d in density]
    base=[2/A,-1/A]
    t=S.symbols("t")
    a,b=[o+t*ds for o,ds in zip(base,spectral)]
    emit("residue2",S.limit(z/(z*(A/2+z*cw)),z,0))
    emit("residue0",S.limit(z/(z*(-A+6*z*cr)),z,0))
    gamma=(a-b)/(2*a+b)
    emit("slip_coefficient",-S.diff(gamma,t).subs(t,0)*A*radius**2/h)
    emit("fault_projector",S.diff((a+b)/(2*a+b)-gamma,t).subs(t,0)*A*radius**2/h)
    emit("mix_weight",(8*(4*c[0]+c[2]+c[4])+24*(4*c[1]+c[3]+c[5])).subs(xi,0))
    emit("fault_contact",S.integrate(weights[4]-q(1,4),(v,0,1))-c[4])
    ell,gg,hbar,cc=S.symbols("ell gg hbar cc",positive=True)
    emit("planck_ratio",(hbar*cc/(32*S.pi**2))/(cc**4/(16*S.pi*gg))/(hbar*gg/cc**3))
    j,s=S.symbols("j s",positive=True)
    integral=S.integrate(S.exp(-s*x**2)/(x**2+j**2),(x,0,S.oo))
    emit("levinson",-2*j/S.pi*S.integrate(1/(x*x+j*j),(x,0,S.oo)))
    emit("well",S.simplify(1-2*j/S.pi*S.exp(-s*j*j)*integral).rewrite(S.erf))
    emit("well_small",S.limit(S.erf(j*S.sqrt(s))/S.sqrt(s),s,0))
    emit("well_ein",4*S.integrate((S.exp(-x)-S.exp(-2*x))/S.sqrt(x),(x,0,S.oo))/S.sqrt(S.pi))
    emit("fault_missing_continuum",S.limit(1-S.erf(j*S.sqrt(s)),s,0))
    # Insert the scalar Weyl form at u=-sz in the sharp proper-time kernel.
    heat=S.symbols("heat");density=(z*z*factors[0].subs({u:-s*z,f:heat})/s).expand()
    local=S.simplify(z/12+S.integrate(density.subs(heat,0),(s,1,S.oo)))
    emit("sharp_constant",local)
    saddle=S.sqrt(S.pi)*density.coeff(heat).subs(s,1)
    emit("sharp_endpoint",-4*saddle)  # integration by parts at the lower limit
    L=S.symbols("L",nonnegative=True)
    ratio=lambda k:S.prod((2*i-1)/(2*L+2*i+1) for i in range(1,k+1))
    moment=sum(weights[1].expand().coeff(v,2*k)*ratio(k) for k in range(3))
    center=S.solve(S.diff(moment,xi),xi)[0]
    emit("scalar_center",center);emit("scalar_min",moment.subs(xi,center))
    nu,kappa=S.symbols("nu kappa",positive=True)
    emit("well_coefficient",S.summation(2*j*kappa/S.sqrt(S.pi),(j,1,nu)))
    # Taking the log of the sharp leading balance fixes the logarithmic drift.
    yreal=S.symbols("yreal",positive=True)
    emit("sharp_drift",4*S.diff(S.log(yreal**q(3,2)/(8*S.sqrt(S.pi))),yreal)*yreal)
    emit("sharp_frequency",S.im(S.sqrt(8*S.pi*S.I)).simplify())
    mass,length,time,charge=S.eye(4).columnspace()
    speed=length-time;G=3*length-mass-2*time;action=mass+2*length-time
    dimA=4*speed-G;dimh=action+speed;density=mass-length-2*time
    for i,vec in enumerate([dimA-2*length-density,dimh-4*length-density,dimh-2*length-dimA,dimh-3*length-dimA]):
        for k,val in enumerate(vec): emit(("dim" if i<3 else "fault_dim")+f"_{i}_{k}",val)
    # Linearized transverse invariants for both polarizations of each external vertex.
    pairs=list(combinations_with_replacement(range(4),2))
    basis=[]
    for i,jj in pairs:
        b=S.zeros(4);b[i,jj]=b[jj,i]=1
        basis.append(b[1:,1:])
    for k,(spin,a1) in enumerate(zip(("scalar","Dirac","Maxwell"),(q(1,6)-xi,q(1,3),-q(2,3)))):
        for i,b in enumerate(basis):
            for jj,d in enumerate(basis):
                tr=(b*d).trace();p=b.trace()*d.trace()
                emit(f"tensor_{spin}_{i}_{jj}",-a1*u*(tr-p)/2+u*u*(factors[2*k]*(tr-p/3)+2*factors[2*k+1]*p))
    write(ROOT/"results/sympy.json",out)
if __name__=="__main__":main()
