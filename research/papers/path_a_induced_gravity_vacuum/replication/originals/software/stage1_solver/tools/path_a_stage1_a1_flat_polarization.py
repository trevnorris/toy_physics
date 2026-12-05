#!/usr/bin/env python3
"""Route B: direct flat-space bubble, contact and volume-subtraction tensors.

Metric derivatives of the densitized scalar, squared Dirac and vector operators
are constructed as Fourier vertices. All ten symmetric metric components are
retained, including the longitudinal entries. No Barnes-Rivers projector is
used to build the loop tensor. Covariant form factors are read only after the
raw tensor has been emitted, for the independent comparison.
"""
import argparse
from functools import lru_cache
import itertools
import json
from pathlib import Path
import sympy as s


def enc(x):
    if isinstance(x,s.MatrixBase):return enc(x.tolist())
    if isinstance(x,s.Basic):return str(x)
    if isinstance(x,dict):return {str(k):enc(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [enc(v) for v in x]
    return x


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--bv',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args();a.output.parent.mkdir(parents=True,exist_ok=True);out={}
    def emit(k,v):
        out[k]=enc(v);a.output.write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps({'key':k,'value':out[k]},sort_keys=True),flush=True)
    q,u,F,xi=s.symbols('q u f xi',real=True)
    alpha,t=s.symbols('alpha t',real=True)
    ls=s.symbols('l0:4',real=True);ks=s.Matrix(ls);Q=s.Matrix([q,0,0,0]);I4=s.eye(4)
    pairs=[(i,j) for i in range(4) for j in range(i,4)]
    basis=[]
    for i,j in pairs:
        h=s.zeros(4);h[i,j]=1;h[j,i]=1;basis.append(h)
    def ricci(h):
        return ((q*q*h+Q*Q.T*s.trace(h)-Q*(h*Q).T-(h*Q)*Q.T)/2).applyfunc(s.expand)
    ric=[ricci(h) for h in basis];R=[s.trace(v) for v in ric]
    def gamma(h):
        return [[[s.I*(Q[b]*h[aa,c]+Q[c]*h[aa,b]-Q[aa]*h[b,c])/2
                   for c in range(4)] for b in range(4)] for aa in range(4)]
    gam=[gamma(h) for h in basis]
    def scalar_curvature_pair(i,j):
        # The net-zero Fourier component of d Gamma^(2) vanishes. Retain both
        # Gamma^(1) Gamma^(1) orderings and the inverse-metric variation.
        g1,g2=gam[i],gam[j]
        value=0
        for mu,aa,bb in itertools.product(range(4),repeat=3):
            value+=(-g1[aa][aa][bb]*g2[bb][mu][mu]-g2[aa][aa][bb]*g1[bb][mu][mu]
                    +g1[aa][mu][bb]*g2[bb][mu][aa]+g2[aa][mu][bb]*g1[bb][mu][aa])
        value-=s.trace(basis[i]*ric[j])+s.trace(basis[j]*ric[i])
        return s.expand(value)
    def metric_contact(i,j):
        H,J=basis[i],basis[j]
        r=[((0,0),0,s.Integer(1)),((1,0),1,-s.trace(H)/4),((0,1),-1,-s.trace(J)/4),
           ((1,1),0,s.trace(H*J)/4+s.trace(H)*s.trace(J)/16)]
        vol=s.trace(H)*s.trace(J)/4-s.trace(H*J)/2
        density=[((0,0),0,I4),((1,0),1,s.trace(H)*I4/2-H),
                 ((0,1),-1,s.trace(J)*I4/2-J),
                 ((1,1),0,vol*I4-s.trace(H)*J/2-s.trace(J)*H/2+H*J+J*H)]
        value=0
        for (pl,cl,vl),(pd,cd,vd),(pr,cr,vr) in itertools.product(r,density,r):
            if tuple(pl[z]+pd[z]+pr[z] for z in [0,1])!=(1,1):continue
            value+=vl*vr*((ks+(cd+cr)*Q).T*vd*(ks+cr*Q))[0]
        return s.expand(value),vol
    pa=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
    gammaD=[s.kronecker_product(pa[0],s.eye(2))]+[s.kronecker_product(pa[1],v) for v in pa]
    emit('setup',{'metric_components':pairs,'Euclidean_momentum':Q,
        'Gaussian_time':'s=1 after k -> k/sqrt(s), q -> sqrt(s)*Q; restore u=sQ^2 and common exp(-s m^2)',
        'master_moments':'f(u)=integral_0^1 exp(-alpha(1-alpha)u); moment t^j=(-d_u)^j f',
        'physical_stress_relation':'The scalar density vertex is transformed by g^(1/4) to flat L2 measure; the two inverse-propagator contact terms from this field redefinition are retained. The Dirac determinant is represented by one half of the squared Dirac operator with its signed bundle trace.',
        'Clifford_residuals':[(gammaD[i]*gammaD[j]+gammaD[j]*gammaD[i]-2*int(i==j)*I4) for i in range(4) for j in range(i,4)]})
    wv=[];wd=[];cv=[];cd=[];vb=[]
    for h in basis:
        vector=[s.Matrix(4,4,lambda aa,bb:s.I*(Q[bb]*h[mu,aa]-Q[aa]*h[mu,bb])/2) for mu in range(4)]
        spin=[sum((vector[mu][aa,bb]*gammaD[aa]*gammaD[bb]/4 for aa in range(4) for bb in range(4)),s.zeros(4)) for mu in range(4)]
        wv.append(vector);wd.append(spin)
        cv.append(sum((-s.I*(2*ks[mu]+Q[mu])*vector[mu] for mu in range(4)),s.zeros(4)))
        cd.append(sum((-s.I*(2*ks[mu]+Q[mu])*spin[mu] for mu in range(4)),s.zeros(4)))
        vb.append(s.expand(-(ks.T*h*(ks+Q))[0]-q*q*s.trace(h)/4))
    emit('direct_flat_vertices',{'base_scalar_vertices':vb,'scalar_curvature_vertices':R,
         'Dirac_connection_vertices':cd,'vector_connection_vertices':cv,'vector_endomorphism_vertices':ric,
         'reverse_vertex':'base and E unchanged; connection vertex changes sign for the returning -Q leg',
         'mass_dependence':'The densitized mass term is constant. Each heat integrand retains exp(-s*m^2); no common-mass replacement is made.'})
    def gaussian(expr):
        total=0
        for powers,co in s.Poly(s.expand(expr),*ls).terms():
            if any(n%2 for n in powers):continue
            moment=s.Integer(1)
            for n in powers:
                if n:moment*=s.factorial2(n-1)/2**(n//2)
            total+=co*moment
        return s.expand(total)
    fp=(1-(1+u/2)*F)/(2*u)
    fpp=s.diff(fp,u)+s.diff(fp,F)*fp
    def duhamel(expr):
        averaged=gaussian(expr.subs(ls[0],ls[0]-alpha*q))
        rem=s.rem(averaged,alpha**2-alpha+t,alpha).subs(alpha,s.Rational(1,2))
        rem=s.expand(rem)
        integrated=rem.coeff(t,0)*F-rem.coeff(t,1)*fp+rem.coeff(t,2)*fpp
        integrated=s.expand(integrated)
        return s.factor(integrated.subs(q**4,u**2).subs(q**2,u))
    tensors={name:s.zeros(10) for name in ['scalar','Dirac','Maxwell']}
    Rdensity=s.zeros(10);Cpairs=s.zeros(10);Rpairs=s.zeros(10);contacts=[]
    for i in range(10):
        for j in range(i,10):
            contact,vol=metric_contact(i,j);contact=gaussian(contact)
            rcontact=scalar_curvature_pair(i,j)
            denR=s.expand(rcontact+s.trace(basis[i])*R[j]/2+s.trace(basis[j])*R[i]/2)
            connD=s.expand(2*sum(s.trace(wd[i][mu]*wd[j][mu]) for mu in range(4)))
            connV=s.expand(2*sum(s.trace(wv[i][mu]*wv[j][mu]) for mu in range(4)))
            base=duhamel(vb[i]*vb[j])-contact.subs(q*q,u)
            sc=base-xi*rcontact.subs(q*q,u)+duhamel(xi*(vb[i]*R[j]+vb[j]*R[i])+xi**2*R[i]*R[j])-vol
            dr=-(4*base-rcontact.subs(q*q,u)-connD.subs(q*q,u)
                 +duhamel(vb[i]*R[j]+vb[j]*R[i]+R[i]*R[j]/4-s.trace(cd[i]*cd[j])))+4*vol
            ve=2*base-rcontact.subs(q*q,u)-connV.subs(q*q,u)
            ve+=duhamel(vb[i]*R[j]+vb[j]*R[i]+s.trace(ric[i]*ric[j])-s.trace(cv[i]*cv[j]))-2*vol
            for name,value in [('scalar',sc),('Dirac',dr),('Maxwell',ve)]:
                tensors[name][i,j]=tensors[name][j,i]=s.factor(value)
            Rdensity[i,j]=Rdensity[j,i]=denR.subs(q*q,u)
            Cpairs[i,j]=Cpairs[j,i]=s.expand(4*s.trace(ric[i]*ric[j])-s.Rational(4,3)*R[i]*R[j]).subs(q**4,u**2)
            Rpairs[i,j]=Rpairs[j,i]=s.expand(2*R[i]*R[j]).subs(q**4,u**2)
            contacts.append({'i':i,'j':j,'scalar_metric_contact':contact,'R_contact':rcontact,
                             'Dirac_connection_contact':connD,'vector_connection_contact':connV,'a0_volume_pair':vol})
        emit('raw_tensors_through_row_'+str(i),tensors)
    emit('contact_operands',contacts)
    emit('raw_complete_polarization_heat_tensors',tensors)
    gauge=s.Matrix(10,4,lambda i,j:int(pairs[i][0]==0)*int(pairs[i][1]==j)+int(pairs[i][1]==0)*int(pairs[i][0]==j))
    for name,matrix in tensors.items():
        emit(name+'_linear_Ward',{'gauge_columns_without_common_Q':gauge,
             'contraction':(matrix*gauge).applyfunc(s.factor),
             'scope':'All ten symmetric metric components at arbitrary Q^2; O(4) covariance rotates the axial Q to any nonzero Euclidean momentum.'})
    # Only now read Route A, after the actual tensor, contacts, and Ward operands.
    oracle=json.loads(a.bv.read_text())['signed_spin_form_factors']
    comparisons={}
    for name,matrix in tensors.items():
        values={key:s.sympify(val,locals={'f':F,'u':u,'xi':xi}) for key,val in oracle[name].items()}
        predicted=values['A1']*Rdensity+values['FW']*Cpairs+values['FR']*Rpairs
        comparisons[name]={'direct_tensor':matrix,'covariant_prediction':predicted.applyfunc(s.factor),
                           'difference':(matrix-predicted).applyfunc(s.factor)}
    emit('Route_A_Route_B_all_momentum_comparison',comparisons)
    emit('curvature_projector_operands',{'EH_pair':Rdensity,'Weyl2_pair':Cpairs,'R2_pair':Rpairs,
         'Barnes_Rivers_relation':'On the transverse symmetric subspace Weyl2 carries spin 2 and R2 carries spin 0; the exact E2 Lorentzian inverse-kernel normalization is supplied separately.'})
    emit('coverage',{'route':'Direct Fourier bubble+contact+tadpole subtraction for squared Laplace-type parents',
         'form_factor_comparison':'All entries at arbitrary u and scalar xi, before the common mass-dependent proper-time integration',
         'Wolfram_route_B':'outstanding','full_stage_A1_complete':False})


if __name__=='__main__':main()
