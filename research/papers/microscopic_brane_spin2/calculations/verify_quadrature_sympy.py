#!/usr/bin/env python3
"""40-digit mpmath quadratures; saved values are comparisons, not quadrature inputs."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import cli,read,write,guarded
from pv_density import density
import mpmath as mp
mp.mp.dps=40
checks=[]
def val(x):return mp.mpf(str(x))
def record(id,v,expected,tol='2e-10'):
    error=abs(v-val(expected));limit=val(tol)*abs(val(expected)) if val(expected) else val(tol)
    checks.append({'id':id,'category':'quadrature','value':mp.nstr(v,38),'reference':str(expected),'relative_tolerance':tol if val(expected) else None,'absolute_tolerance':tol if not val(expected) else None,'absolute_error':mp.nstr(error,8),'relative_error':mp.nstr(error/abs(val(expected)),8) if val(expected) else None,'ok':bool(error<limit),'negative_control':False})

def main():
 inp,out=cli();guarded();data=read(inp)
 for row in data['pv']:
  a,m=val(row['alpha']),val(row['mu']);M1,M2=map(val,row['masses']);Q=val(row['Q'])
  weights=[mp.mpf(1),(M2*M2-m*m)/(M1*M1-M2*M2),(m*m-M1*M1)/(M1*M1-M2*M2)]
  def integ(t):
   q=mp.exp(t)-1;return mp.exp(t)*sum(c*density(q,mass,a,mp.mpf("3.5")) for c,mass in zip(weights,[m,M1,M2]))
  bounds=[mp.mpf(0)]+[mp.log(1+x) for x in [m,1,mp.sqrt(M1),mp.sqrt(M2),M1,M2,Q] if 0<x<=Q]
  result=mp.quad(integ,sorted(set(bounds)))
  record('PV-'+row['id'],result,row['saved'],'1e-7' if a==0 else '2e-10')
 for row in data['d1']:
  a,c,kap,Q=[val(row[x]) for x in ('a','c','kappa','Q')]
  def f(q,which):
   if not q:return mp.mpf(0)
   E=q*mp.sqrt(1+kap*q*q);e=c*q
   I=q*q*(E+a*e)**2/(2*E*e*(E+e));K=E*e/(2*(E+e));T=a*(a+1)*q*q/(4*E)
   d={'psi':(T-I-K/(3*c*c))/2,'W':(T-2*I/3-2*K/(3*c*c))/2,'rho':-q*q/(4*E)}
   return d[which]*q*q/(2*mp.pi**2)
  for species in ('psi','W','rho'):
   expect=row['rho'] if species=='rho' else row['saved'][species]['delta_c_over_c']
   record('D1-'+row['id']+'-'+species,mp.quad(lambda q:f(q,species),[0,Q]),expect)
 # Positive continuum representation of the same exact RS-II Bessel kernel.
 for i,row in enumerate(data['rs']):
  kr=val(row['kr'])
  def f(z):
   if not z:return mp.mpf(0)
   return 8*mp.exp(-kr*z)/(3*mp.pi**2*z*(mp.besselj(1,z)**2+mp.bessely(1,z)**2))
  record('RS-'+str(i),mp.quad(f,[0,1/kr,1,mp.inf]),row['delta_Phi'])
 for i,row in enumerate(data['dgp']):
  xx=val(row['r_over_rc']);v=2/mp.pi*mp.quad(lambda u:mp.exp(-xx*u)/(1+u*u),[0,1,mp.inf])
  record('DGP-'+str(i),v,row['F_quadrature'])
  closed=2/mp.pi*(mp.sin(xx)*mp.ci(xx)+mp.cos(xx)*(mp.pi/2-mp.si(xx)))
  record('DGP-identity-'+str(i),v-closed,0,'1e-32')
 for i,row in enumerate(data['rays']):
  g=val(row['gradient']);flight=2*mp.quad(lambda xx:1/(1+g*xx),[-1,1]);force=(2/(1+g)-2/(1-g))/flight
  base=2*g/((1-g*g)*mp.log((1+g)/(1-g)))
  p,q,ss=[val(row[x]) for x in ('p','q','s')];ratio=(p*base+q*ss)/(p+q*ss)
  record('bounce-'+str(i),ratio,row['ratio'])
  record('bounce-identity-'+str(i),-force/g-base,0,'1e-32')
 # Direct spectral sums against asymptotic expansion: scaled cubic remainders are diagnostics.
 spectra=[]
 for tt in [mp.mpf('0.02'),mp.mpf('0.01'),mp.mpf('0.005')]:
  s2=tt*mp.nsum(lambda l:(2*l+1)*mp.exp(-tt*l*(l+1)),[0,mp.inf])
  s4=6*tt*tt*mp.nsum(lambda l:(l+1)*(l+2)*(2*l+3)/6*mp.exp(-tt*l*(l+3)),[0,mp.inf])
  spectra.append({'s':str(tt),'S2_remainder_over_s3':str((s2-1-tt/3-tt*tt/15)/tt**3),'S4_remainder_over_s3':str((s4-1-2*tt-29*tt*tt/15)/tt**3)})
 write(out,{'engine':'SymPy/mpmath','version':mp.__version__,'precision_digits':mp.mp.dps,'checks':checks,'spectral_remainders':spectra})
 print(json.dumps({'checks':len(checks),'failed':[x['id'] for x in checks if not x['ok']]}))
 if not all(x['ok'] for x in checks):raise SystemExit(1)
if __name__=='__main__':main()
