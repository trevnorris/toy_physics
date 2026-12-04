#!/usr/bin/env python3
"""Literal static-metric curvature, matter metric variation and radial EL equations."""
import sys
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import *
import sympy as s
inp,out=cli();guarded();rows=[];objects={}
def emit(n,e):rows.append(dict(id=n,category='algebraic',value=str(s.simplify(e)),negative_control=False))
t,r,th,ph=s.symbols('t r theta phi',real=True);coords=[t,r,th,ph]
nu=s.Function('nu')(r);lam=s.Function('lambda')(r)
metric=s.diag(s.exp(2*nu),-s.exp(2*lam),-r*r,-r*r*s.sin(th)**2);inv=metric.inv()
@lru_cache(None)
def Gamma(i,j,k):return s.simplify(sum(inv[i,d]*(s.diff(metric[d,k],coords[j])+s.diff(metric[d,j],coords[k])-s.diff(metric[j,k],coords[d]))/2 for d in range(4)))
def Ricci(i,j):
 return s.simplify(sum(s.diff(Gamma(k,i,j),coords[k])-s.diff(Gamma(k,i,k),coords[j])+sum(Gamma(k,k,l)*Gamma(l,i,j)-Gamma(k,j,l)*Gamma(l,i,k) for l in range(4)) for k in range(4)))
ric=[Ricci(i,i) for i in range(4)];scalar=s.simplify(sum(inv[i,i]*ric[i] for i in range(4)))
G=[s.simplify(inv[i,i]*ric[i]-scalar/2) for i in range(2)]
objects['Einstein_mixed_tt_rr']=[str(x) for x in G]
kappa,eps,pressure=s.symbols('kappa epsilon p_r',positive=True);m=s.Function('m')(r);F=1-kappa*m/(4*s.pi*r)
gm=[s.simplify(x.subs(lam,-s.log(F)/2).doit()) for x in G]
mass_rhs=s.solve(gm[0]-kappa*eps,s.diff(m,r))[0]
lapse_rhs=s.solve(gm[1]+kappa*pressure,s.diff(nu,r))[0]
objects['mass_rhs']=str(mass_rhs);objects['lapse_rhs']=str(lapse_rhs)
emit('Einstein-mass',mass_rhs-4*s.pi*r*r*eps)
emit('Einstein-lapse',lapse_rhs-kappa*(m+4*s.pi*r**3*pressure)/(8*s.pi*r*r*F))
alpha,eta,wp,wm=s.symbols('alpha eta wp wm',positive=True)
u=s.Function('u')(r);fp=s.Function('fp')(r);fm=s.Function('fm')(r);a=s.Function('a')(r)
du,dp,dm,da=[s.diff(q,r) for q in [u,fp,fm,a]]
V=(u*u-1)**2/(8*eta**2);trap=u*u*(fp*fp+fm*fm);grad=du**2/2+dp**2+dm**2;time=(wp-a)**2*fp**2+(wm+a)**2*fm**2
gt,gr=s.symbols('gtt grr',real=True)
L=gr*grad+gt*time-V-trap-gt*gr*da**2/(2*alpha)
metric_sub={gt:s.exp(-2*nu),gr:-s.exp(-2*lam)}
epsilon=s.simplify((2*gt*s.diff(L,gt)-L).subs(metric_sub))
pr=s.simplify(-(2*gr*s.diff(L,gr)-L).subs(metric_sub))
electric=s.exp(-2*(nu+lam))*da**2/(2*alpha)
objects['epsilon_from_metric_variation']=str(epsilon);objects['pr_from_metric_variation']=str(pr)
emit('gravity-epsilon',epsilon-(s.exp(-2*lam)*grad+V+trap+s.exp(-2*nu)*time+electric))
emit('gravity-pressure',pr-(s.exp(-2*lam)*grad-V-trap+s.exp(-2*nu)*time-electric))
radial=r*r*s.exp(nu+lam)*L.subs(metric_sub)
friction=2/r+s.diff(nu,r)-s.diff(lam,r)
expected=[s.diff(u,r,2)+friction*du-s.exp(2*lam)*(u*(u*u-1)/(2*eta**2)+2*u*(fp**2+fm**2)),s.diff(fp,r,2)+friction*dp+s.exp(2*lam)*(s.exp(-2*nu)*(wp-a)**2-u*u)*fp,s.diff(fm,r,2)+friction*dm+s.exp(2*lam)*(s.exp(-2*nu)*(wm+a)**2-u*u)*fm,s.diff(a,r,2)+(2/r-s.diff(nu,r)-s.diff(lam,r))*da+2*alpha*s.exp(2*lam)*((wp-a)*fp**2-(wm+a)*fm**2)]
factors=[-r*r*s.exp(nu-lam),-2*r*r*s.exp(nu-lam),-2*r*r*s.exp(nu-lam),r*r*s.exp(-nu-lam)/alpha]
for name,q,dq,factor,eq in zip(['u','plus','minus','a'],[u,fp,fm,a],[du,dp,dm,da],factors,expected):
 el=s.simplify((s.diff(s.diff(radial,dq),r)-s.diff(radial,q))/factor);objects['curved-EL-'+name]=str(el);emit('curved-EL-'+name,el-eq)
write(out,{'engine':'SymPy','version':s.__version__,'checks':rows,'objects':objects,'scope':'Static spherical interior Einstein tensor from Christoffels, epsilon/pr from matter metric variation, all four radial EL equations. Curved ADM first-law boundary variations are evidence-only, not a claim of this finite derivation.'})
