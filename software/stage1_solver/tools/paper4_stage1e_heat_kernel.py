#!/usr/bin/env python3
"""Spectral derivation of scalar HK coefficients; bundle curvature contractions.
Sphere spectra follow directly from scalar spherical harmonics. Final HK weights
are solved from these spectra, not entered as the reduced effective action.
"""
import argparse,json,math
from pathlib import Path
import sympy as s
import numpy as np

def enc(x):
    if isinstance(x,s.MatrixBase):return enc(x.tolist())
    if isinstance(x,s.Basic):return str(x)
    if isinstance(x,dict):return {str(k):enc(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [enc(v) for v in x]
    if isinstance(x,np.generic):return x.item()
    return x

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);a=ap.parse_args();cfg=json.loads(a.input.read_text());out={'base_commit':cfg['base_commit']}
    def emit(k,v):
        out[k]=enc(v);a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    l,t=s.symbols('l t',positive=True);hks={};spectra={}
    for n in [2,4]:
        d=s.expand((2*l+n-1)*s.prod(l+j for j in range(1,n-1))/s.factorial(n-1))
        f=d*s.exp(-t*l*(l+n-1));x=s.symbols('x',positive=True);amin=s.Rational(n-1,2)
        poly=s.Poly(d.subs(l,x-amin),x);integ=0
        for (power,),co in poly.terms():
            # Integral of x^odd exp(-t x^2) from amin to infinity.
            integ+=co*s.uppergamma(s.Rational(power+1,2),t*amin**2)/(2*t**s.Rational(power+1,2))*s.exp(t*amin**2)
        em=integ+f.subs(l,0)/2
        for m in range(1,5):em-=s.bernoulli(2*m)/s.factorial(2*m)*s.diff(f,l,2*m-1).subs(l,0)
        vol=2*s.pi**s.Rational(n+1,2)/s.gamma(s.Rational(n+1,2))
        normalized=s.simplify((4*s.pi*t)**s.Rational(n,2)*em/vol)
        hks[n]=s.series(normalized,t,0,3).removeO().expand();spectra[n]={'eigenvalue':l*(l+n-1),'degeneracy':d,'integral':s.simplify(integ),'normalized_HK':hks[n]}
    emit('spectral_heat_kernels',spectra)
    bg={'S4':(hks[4],[[0,1,2,3]]),'S2_R2':(hks[2],[[0,1]]),'S2_S2':(s.series(hks[2]**2,t,0,3).removeO(),[[0,1],[2,3]])}
    pa=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
    gam=[s.kronecker_product(pa[0],s.eye(2))]+[s.kronecker_product(pa[1],z) for z in pa]
    background=[];invariant_rows=[];scalar2=[];ferm2=[];vector2=[]
    # Connection-curvature coefficient from exact constant-field magnetic heat kernel.
    z=s.symbols('z');mag=s.series(z/s.sinh(z),z,0,3).removeO();omega_co=mag.coeff(z,2)/(-2)
    for name,(heat,blocks) in bg.items():
        Rm=s.MutableDenseNDimArray.zeros(4,4,4,4)
        for block in blocks:
            for i in block:
                for j in block:
                    for k in block:
                        for ll in block:Rm[i,j,k,ll]=int(i==k)*int(j==ll)-int(i==ll)*int(j==k)
        Ric=s.Matrix(4,4,lambda i,j:sum(Rm[k,i,k,j] for k in range(4)));R=s.trace(Ric);Ric2=s.trace(Ric*Ric);Rm2=sum(v*v for v in Rm._array)
        OmD=s.zeros(4);OmV=s.zeros(4)
        for i in range(4):
            for j in range(4):
                od=sum((Rm[i,j,k,ll]*gam[k]*gam[ll]/4 for k in range(4) for ll in range(4)),s.zeros(4))
                ov=s.Matrix(4,4,lambda k,ll:Rm[k,ll,i,j]);OmD+=od*od;OmV+=ov*ov
        # Universal base coefficients obtained from the scalar spectral inverse problem below.
        b2=s.expand(heat).coeff(t,2);a1=s.expand(heat).coeff(t,1)
        Ed=R*s.eye(4)/4;Ev=Ric
        dd=4*b2+s.trace(Ed*Ed/2-R*Ed/6+omega_co*OmD)
        vv=4*b2+s.trace(Ev*Ev/2-R*Ev/6+omega_co*OmV)-2*b2
        row=[R**2,Ric2,Rm2];invariant_rows.append(row);scalar2.append(b2);ferm2.append(-dd);vector2.append(vv)
        background.append({'name':name,'R':R,'Ricci_squared':Ric2,'Riemann_squared':Rm2,'scalar_a1':a1,'scalar_a2':b2,'Dirac_signed_a1':-s.trace(R*s.eye(4)/6-Ed),'Maxwell_with_ghost_a1':s.trace(R*s.eye(4)/6-Ev)-2*R/6,'Dirac_Omega_squared_trace':s.trace(OmD),'vector_Omega_squared_trace':s.trace(OmV),'Dirac_signed_a2':-dd,'Maxwell_ghost_a2':vv})
    X=s.Matrix(invariant_rows);co_s=X.inv()*s.Matrix(scalar2);co_f=X.inv()*s.Matrix(ferm2);co_v=X.inv()*s.Matrix(vector2)
    R,Rc2,Rm2,xi=s.symbols('R Ricci2 Riemann2 xi',real=True)
    inv=s.Matrix([R**2,Rc2,Rm2]);scalar=s.expand(co_s.dot(inv)+R**2*(xi**2/2-xi/6));ferm=co_f.dot(inv);vector=co_v.dot(inv)
    # Local Box R coefficient from a conformal metric insertion in the scalar heat equation.
    tau,Xmom=s.symbols('tau Xmom');dexpr=(4+Xmom*(2*(tau**2-tau+1)-6*xi))*s.series(s.exp(-Xmom*tau*(1-tau)),Xmom,0,3).removeO()
    conf=s.integrate(s.series(dexpr,Xmom,0,3).removeO(),(tau,0,1))-4
    boxR=s.simplify(-conf.expand().coeff(Xmom,2)/6)
    # Change invariant basis by solving linear equations, retaining the Euler density.
    w,euler,rr=s.symbols('C2 Euler4 R2');basis={Rc2:(w-euler)/2+R**2/3,Rm2:2*w-euler+R**2/3}
    def cv(expr):return s.simplify(s.expand(expr.subs(basis,simultaneous=True)))
    emit('curved_background_inverse_problem',{'backgrounds':background,'invariant_matrix':X,'determinant':X.det(),'scalar_solved_weights':co_s,'Dirac_signed_weights':co_f,'Maxwell_ghost_weights':co_v,'constant_connection_HK':mag,'Omega2_weight_from_magnetic_kernel':omega_co,'scalar_a2':scalar,'scalar_BoxR_coefficient':boxR,'conformal_heat_insertion':s.expand(conf),'scalar_C_E_R_basis':cv(scalar),'Dirac_C_E_R_basis':cv(ferm),'Maxwell_C_E_R_basis':cv(vector)})
    N0,Nf,Nv=s.symbols('N0 Nhalf N1',nonnegative=True);La,mu,hbar,c=s.symbols('Lambda mu hbar c',positive=True)
    # a1 obtained on three backgrounds, equal invariant coefficient.
    As1=s.simplify(background[0]['scalar_a1']/background[0]['R']-xi)
    Af1=s.simplify(background[0]['Dirac_signed_a1']/background[0]['R']);Av1=s.simplify(background[0]['Maxwell_with_ghost_a1']/background[0]['R'])
    n0=N0-4*Nf+2*Nv;aa1=s.expand(N0*As1+Nf*Af1+Nv*Av1);aa2=cv(N0*scalar+Nf*ferm+Nv*vector)
    cw=s.expand(aa2).coeff(w);cr=s.expand(aa2).coeff(R,2)
    pref=hbar*c/(32*s.pi**2);log=s.log(La**2/mu**2)
    qroot=s.solve(cr,xi)
    emit('multiplet',{'signed_a0':n0,'a1_R_coefficient':aa1,'a2_local':aa2,'a2_C2_coefficient':cw,'a2_R2_coefficient':cr,'R2_zero_xi_roots':qroot,
        'C2_weights':[s.diff(cw,z) for z in (N0,Nf,Nv)],'G_inverse_leading':s.simplify(16*s.pi/c**4*pref*La**2*aa1),
        'Lorentz_EH_A':pref*La**2*aa1,'Lorentz_cR_local':pref*log*cr,'Lorentz_cW_local':pref*log*cw,
        'Euclidean_determinant_convention':'Gamma_E=+hbar/2 Tr log P for a real scalar, log P=-integral ds exp(-sP)/s; additive vacuum constant not reset.',
        'vacuum_density_in_this_propertime_convention':-pref*n0*La**4/2,
        'proper_time_mass_integrals':{'I0':(La**4*s.exp(-mu**2/La**2)-mu**2*La**2*s.exp(-mu**2/La**2)+mu**4*s.expint(1,mu**2/La**2))/2,'I1':La**2*s.exp(-mu**2/La**2)-mu**2*s.expint(1,mu**2/La**2),'I2':s.expint(1,mu**2/La**2)},
        'massless_gauge_IR':'I2(0) diverges. The displayed local logarithm is a matching-scale expression; the full massless determinant contains nonlocal curvature logarithms, not a unique finite local cW without an IR scale.'})
    checks=[]
    for tt in cfg['heat_times']:
        ls=np.arange(cfg['spectral_terms'],dtype=float);h2=float(tt*np.sum((2*ls+1)*np.exp(-tt*ls*(ls+1))));h4=float(6*tt**2*np.sum(((ls+1)*(ls+2)*(2*ls+3)/6)*np.exp(-tt*ls*(ls+3))))
        checks.append({'t':tt,'S2_exact_sum':h2,'S2_a0_a1_a2':float(hks[2].subs(t,tt)),'S4_exact_sum':h4,'S4_a0_a1_a2':float(hks[4].subs(t,tt))})
    emit('numerical_spectral_checks',checks)
    if not all(np.isfinite(z) for row in checks for z in row.values()):raise RuntimeError('Nonfinite raw spectral check.')
if __name__=='__main__':main()
