#!/usr/bin/env python3
"""New high-precision RN quadrature, with no numerical defect solver or old imports."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import *
import mpmath as mp
root,out=cli();guarded();mp.mp.dps=100;rows=[];objects=[]
eps=mp.mpf('1e-18')
def integrals(r0,m,q2,R):
 end=mp.acos(r0/R);a=m/r0;d=q2/r0**2;F0=1-2*a+d
 def angle(t):
  c=mp.cos(t);U=c+1/(1+c);V=1+c*c
  return 1/mp.sqrt(1-2*a*U+d*V)
 def time(t):
  c=mp.cos(t);return r0*mp.sqrt(F0)*angle(t)/(c*c*(1-2*a*c+d*c*c))
 return 2*mp.quad(angle,[0,end/2,end]),2*mp.quad(time,[0,end/2,end])
def ray(m,q2,R,fixed):
 if fixed=='endpoint':
  r0=mp.findroot(lambda r:integrals(r,m,q2,R)[0]-2*mp.acos(1/R),(mp.mpf(1),1+4*R*(abs(m)+abs(q2))+mp.mpf('1e-10')),solver='secant')
 else:r0=mp.findroot(lambda r:r*r/(1-2*m/r+q2/r**2)-1,(mp.mpf(1),mp.mpf('1.00001')))
 angle,time=integrals(r0,m,q2,R)
 return time-2*mp.sqrt(R*R-1),r0/mp.sqrt(1-2*m/r0+q2/r0**2),time,r0
for S in [16,32,64]:
 for kind in ['endpoint','fixedb']:
  tm,bm,rawm,rm=ray(-eps,0,S,kind);tp,bp,rawp,rp=ray(eps,0,S,kind);tq,_,_,_=ray(0,eps*eps,S,kind)
  vals={'c1':(tp-tm)/(2*eps),'c2_mass':(tp+tm)/(2*eps**2),'c2_charge':tq/(eps**2),'db_dm':(bp-bm)/(2*eps)}
  objects.append({'S':S,'kind':kind,'epsilon':str(eps),'t_plus':mp.nstr(tp,80),'t_minus':mp.nstr(tm,80),'t_charge':mp.nstr(tq,80),'coefficients':{k:mp.nstr(v,70) for k,v in vals.items()}})
  for key,val in vals.items():rows.append(dict(id=f'quadrature-{kind}-{S}-{key}',category='paired_value',value=mp.nstr(val,70),negative_control=False))
  if S==16 and kind=='endpoint':
   # Corrupt the time integrand by omitting its sqrt(F(r0)) factor,
   # while keeping the independently solved trajectory fixed.
   badc1=(rawp/mp.sqrt(1-2*eps/rp)-rawm/mp.sqrt(1+2*eps/rm))/(2*eps)
   mutation=badc1-vals['c1'];objects.append({'control':'omit turning-point lapse in time integrand','original_c1':mp.nstr(vals['c1'],70),'corrupted_c1':mp.nstr(badc1,70)})
   rows.append(dict(id='bad-quadrature-lapse-factor',category='mutation',value=mp.nstr(mutation,70),negative_control=True))
write(out,{'engine':'mpmath (SymPy leg)','version':mp.__version__,'checks':rows,'objects':objects,'scope':'Central finite differences of new analytic RN quadratures at epsilon=1e-18, 100-digit working precision. No historical geodesic replay.'})
