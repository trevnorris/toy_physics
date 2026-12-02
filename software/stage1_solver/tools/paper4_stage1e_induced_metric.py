#!/usr/bin/env python3
"""Expand the EH/curvature parents, construct full Hessians and cubic Ward vertices."""
import argparse,itertools,json
from pathlib import Path
import sympy as s
import numpy as np
from paper4_stage1e_foundations import curvature,enc

eta=s.diag(1,-1,-1,-1);sign=[1,-1,-1,-1];pairs=[(i,j) for i in range(4) for j in range(i,4)]
bases=[]
for i,j in pairs:
    b=s.zeros(4);b[i,j]=1;b[j,i]=1;bases.append(b)

def gamma1(h,p,imag=False):
    f=s.I if imag else 1
    return [[[f*sign[a]*(p[b]*h[a,d]+p[d]*h[a,b]-p[a]*h[b,d])/2 for d in range(4)] for b in range(4)] for a in range(4)]

def contraction(gam,gb,dens):
    return sum(dens[m,n]*(sum(gam[a][m][n]*gb[b][a][b]-gam[a][m][b]*gb[b][n][a] for a in range(4) for b in range(4))) for m in range(4) for n in range(4) if dens[m,n]!=0)

def linear_curvature(h,p):
    ga=gamma1(h,p)
    rm=s.MutableDenseNDimArray.zeros(4,4,4,4)
    for a,b,c,d in itertools.product(range(4),repeat=4):rm[a,b,c,d]=sign[a]*(p[c]*ga[a][d][b]-p[d]*ga[a][c][b])
    ric=s.Matrix(4,4,lambda b,d:sum(sign[a]*rm[a,b,a,d] for a in range(4)));r=s.trace(eta*ric)
    rm2=sum(sign[a]*sign[b]*sign[c]*sign[d]*rm[a,b,c,d]**2 for a,b,c,d in itertools.product(range(4),repeat=4))
    ric2=s.trace(eta*ric*eta*ric)
    return ric,r,s.expand(rm2-2*ric2+r*r/3)

def quadratic(h,p,A,B,C):
    ga=gamma1(h,p);ric,r,c2=linear_curvature(h,p)
    return s.expand(A*contraction(ga,ga,eta)+B*r*r+C*c2)

def makeH(p,A,B,C):
    vs=s.symbols('h0:10');h=sum((x*b for x,b in zip(vs,bases)),s.zeros(4));L=quadratic(h,p,A,B,C)
    return s.hessian(L,vs),L,vs

def projectors(p):
    p=s.Matrix(p);up=eta*p;p2=(p.T*up)[0];th=eta-up*up.T/p2
    p2mat=s.zeros(10);p0mat=s.zeros(10)
    for i,bi in enumerate(bases):
        for j,bj in enumerate(bases):
            p2mat[i,j]=sum(bi[a,b]*bj[c,d]*((th[a,c]*th[b,d]+th[a,d]*th[b,c])/2-th[a,b]*th[c,d]/3) for a,b,c,d in itertools.product(range(4),repeat=4) if bi[a,b]!=0 and bj[c,d]!=0)
            p0mat[i,j]=sum(bi[a,b]*bj[c,d]*th[a,b]*th[c,d]/3 for a,b,c,d in itertools.product(range(4),repeat=4) if bi[a,b]!=0 and bj[c,d]!=0)
    return p2mat,p0mat

def vertex2(ha,pa,hb,pb):
    ga=gamma1(ha,pa,True);gb=gamma1(hb,pb,True)
    return s.expand(contraction(ga,gb,eta)+contraction(gb,ga,eta))

def vertex3(hs,ps):
    gam=[gamma1(h,p,True) for h,p in zip(hs,ps)];value=0
    for i,j,k in itertools.permutations(range(3)):
        h=hs[i];den=s.trace(eta*h)*eta/2-eta*h*eta
        g2=[[[ -sum((eta*h)[a,e]*gam[j][e][b][d] for e in range(4)) for d in range(4)] for b in range(4)] for a in range(4)]
        value+=contraction(gam[j],gam[k],den)+contraction(g2,gam[k],eta)+contraction(gam[k],g2,eta)
    return s.simplify(value)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args();cfg=json.loads(ar.input.read_text());out={'base_commit':cfg['base_commit']}
    def emit(k,v):
        out[k]=enc(v);ar.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    A,B,C,w,k,z=s.symbols('A B C omega_over_c k p_squared',real=True);p=[w,0,0,k]
    H,L,vs=makeH(p,A,B,C);hTT=s.zeros(10,1);hTT[pairs.index((1,2))]=1
    theta=eta-s.Matrix(p)*s.Matrix(p).T/(w*w-k*k);v0=s.Matrix([theta[i,j] for i,j in pairs])
    lam2=s.factor((hTT.T*H*hTT)[0]/2);lam0=s.factor((v0.T*H*v0)[0]/3)
    P2,P0=projectors(p);res=(H-lam2*P2-lam0*P0).applyfunc(s.simplify)
    gauge=s.Matrix(10,4,lambda i,j:p[pairs[i][0]]*int(pairs[i][1]==j)+p[pairs[i][1]]*int(pairs[i][0]==j))
    vals={w:5,k:2,A:7,B:s.Rational(1,5),C:s.Rational(1,9)}
    emit('Hessian_axial',{'basis':pairs,'EH_parent_representation':'sqrt(-g) g^(mn) (Gamma^a_mn Gamma^b_ab - Gamma^a_mb Gamma^b_na), equal to the supplied opposite-R EH density up to a total derivative','quadratic_parent':L,'Hessian':H,'gauge_columns':gauge,'gauge_residual':(H*gauge).applyfunc(s.simplify),'tensor_eigenvalue':lam2,'scalar_eigenvalue':lam0,'projector_residual':res,'generic_parameter_rank':H.subs(vals).rank()})
    pg=[s.Rational(x) for x in cfg['off_axis_momentum']];Hg,Lg,vg=makeH(pg,A,B,C);p2=(s.Matrix(pg).T*eta*s.Matrix(pg))[0];P2g,P0g=projectors(pg)
    l2=s.factor(lam2.subs({w:s.sqrt(z),k:0}));l0=s.factor(lam0.subs({w:s.sqrt(z),k:0}));rg=(Hg-l2.subs(z,p2)*P2g-l0.subs(z,p2)*P0g).applyfunc(s.simplify)
    gg=s.Matrix(10,4,lambda i,j:pg[pairs[i][0]]*int(pairs[i][1]==j)+pg[pairs[i][1]]*int(pairs[i][0]==j))
    pole2=s.solve(l2/z,z);pole0=s.solve(l0/z,z)
    emit('Hessian_off_axis_and_poles',{'momentum':pg,'Hessian':Hg,'projector_residual':rg,'gauge_residual':(Hg*gg).applyfunc(s.simplify),'rank':Hg.subs({A:7,B:s.Rational(1,5),C:s.Rational(1,9)}).rank(),'spin2_inverse_partial_fractions':s.apart(1/l2,z),'spin0_inverse_partial_fractions':s.apart(1/l0,z),'mass2_squared':pole2,'mass0_squared':pole0,'mass2_residue':[s.simplify(1/s.diff(l2,z).subs(z,x)) for x in pole2],'mass0_residue':[s.simplify(1/s.diff(l0,z).subs(z,x)) for x in pole0],'massless_spin2_residue':s.limit(z/l2,z,0),'massless_spin0_constraint_residue':s.limit(z/l0,z,0)})
    # Saturate with conserved static dust; derive lapse/spatial response from projectors.
    q,m0,m2,r=s.symbols('q m0 m2 r',positive=True);pp=[0,0,0,q];PT,PS=projectors(pp)
    # Matrix index contraction in source amplitudes: source cov components only 00.
    invt=s.apart((s.Rational(2,3)/l2+s.Rational(1,3)/l0).subs(z,-q*q),q)
    # Spatial xx component P2_xx00=+1/3 and P0_xx00=-1/3 for static transverse plane.
    invx=s.apart((s.Rational(1,3)/l2-s.Rational(1,3)/l0).subs(z,-q*q),q)
    transformed=[]
    for name,f in [('h00',invt),('hxx',invx)]:
        parts=s.apart(f.subs({B:A/(6*m0*m0),C:-A/(2*m2*m2)}),q)
        ca=s.simplify(s.limit(parts*q*q,q,0));cb=s.simplify(s.limit(parts*(q*q+m0*m0),q,s.I*m0));cc=s.simplify(s.limit(parts*(q*q+m2*m2),q,s.I*m2))
        transformed.append({'component':name,'Fourier_partial_fractions':parts,'radial_transform_times_4pi_r':s.simplify(ca+cb*s.exp(-m0*r)+cc*s.exp(-m2*r)),'relative_to_massless':s.simplify((ca+cb*s.exp(-m0*r)+cc*s.exp(-m2*r))/ca)})
    hk=json.loads(Path(cfg['heat_kernel']).read_text());a1=s.sympify(hk['multiplet']['a1_R_coefficient']);cw=s.sympify(hk['multiplet']['a2_C2_coefficient']);ell=s.symbols('ell_log',positive=True)
    emit('static_potentials_and_scale',{'transforms':transformed,'m2_over_Lambda_squared':s.factor(-a1/(2*cw*ell)),'ell_log_definition':'ln(Lambda^2/matching_scale^2); a local derivative-expansion scale, not a new field','tachyon_scope':'The real decaying Yukawa form assumes positive pole mass squared. A negative mass squared gives oscillatory/unstable response and requires a prescription; no decaying Yukawa or stable vacuum is asserted in that case.'})
    # Exact cubic Ward contraction at momentum-conserving generic rational modes.
    p1=s.Matrix([2,1,0,1]);p2v=s.Matrix([1,0,2,-1]);px=-p1-p2v
    h1=s.Matrix([[1,2,0,1],[2,0,1,0],[0,1,2,1],[1,0,1,-1]])
    h2=s.Matrix([[0,1,2,0],[1,1,0,2],[2,0,-1,1],[0,2,1,1]]);xi=s.Matrix([1,2,-1,1]);xil=eta*xi
    dg0=s.I*(px*xil.T+xil*px.T)
    def dg1(h,pv):return s.I*((xi.dot(pv))*h+px*(h*xi).T+(h*xi)*px.T)
    d03=vertex3([h1,h2,dg0],[p1,p2v,px]);d12=vertex2(dg1(h1,p1),p1+px,h2,p2v)+vertex2(h1,p1,dg1(h2,p2v),p2v+px)
    emit('cubic_Ward',{'momenta':[p1,p2v,px],'h1':h1,'h2':h2,'xi_contravariant':xi,'delta0_S3':d03,'delta1_S2':s.simplify(d12),'sum':s.simplify(d03+d12),'scope':'Parent Gamma expansion through cubic order, evaluated at a generic exact rational momentum-conserving triple. No EH cubic coefficient is fitted.'})
    # Quadratic source is coordinate dependent: exact flat pullback x0_new=x0+eps*x*y.
    t,x,y,zz,e=s.symbols('x0 x y z epsilon',real=True);xx=[t,x,y,zz];f=x*y;d=s.Matrix([s.diff(f,v) for v in xx]);one=s.Matrix([1,0,0,0]);hh1=one*d.T+d*one.T;hh2=d*d.T
    # Curvature of the full pullback is exactly flat; second-order curvature of h1 alone is not.
    gp=eta+e*hh1+e**2*hh2;_,_,fullG=curvature(gp,xx)
    glinear=eta+e*hh1;_,_,linearG=curvature(glinear,xx)
    g2=(linearG.applyfunc(lambda z:s.diff(z,e,2).subs({e:0,x:0,y:0})/2)).applyfunc(s.simplify)
    emit('quadratic_source_coordinate_test',{'coordinate_map':'x0_new=x0+epsilon*x*y; spatial coordinates unchanged','h1':hh1,'h2':hh2,'Einstein_full_pullback':fullG,'quadratic_Einstein_h1_at_origin':g2,'scope':'A nonzero G^(2)[h1] with zero full G demonstrates compensation by G^(1)[h2], so the isolated quadratic gravitational source is not a gauge-invariant tensor.'})
    # Vary the actual minisuperspace R+R^2 parent with independent lapse.
    aa=s.Function('a')(t);nn=s.Function('N')(t);fl=s.diag(nn**2,-aa**2,-aa**2,-aa**2);_,Rf,_=curvature(fl,xx);rho=s.symbols('rho_vac');LF=nn*aa**3*(A*Rf+B*Rf**2-rho)
    EL=s.simplify(s.diff(LF,nn)-s.diff(s.diff(LF,s.diff(nn,t)),t)+s.diff(s.diff(LF,s.diff(nn,t,2)),t,2))
    elN=s.simplify(EL.subs({nn:1,s.diff(nn,t):0,s.diff(nn,t,2):0,s.diff(nn,t,3):0})/aa**3)
    hv=s.symbols('H_length',real=True);constant=s.simplify(elN.subs({aa:s.exp(hv*t),s.diff(aa,t):hv*s.exp(hv*t),s.diff(aa,t,2):hv**2*s.exp(hv*t),s.diff(aa,t,3):hv**3*s.exp(hv*t)}))
    emit('FLRW_parent_variation',{'R':Rf,'minisuperspace_parent':LF,'lapse_EL_N1_over_a3':elN,'constant_H_constraint':constant,'constant_H_squared':s.solve(constant,hv**2),'time_conversion':'H_time=c*H_length','q_equation':'d_mu epsilon_prime(q)=0; for supplied nonzero chi_inv, q_dot=0','general_FLRW_scope':'At nonzero cR the lapse constraint contains derivatives of a. The constant-H branch has algebraic H^2; generic initial data do not define a unique H^2(q) alone.'})
if __name__=='__main__':main()
