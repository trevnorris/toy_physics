"""Post-baseline single-mouth Galerkin/RATTLE experiment. No baseline imports.
Exact symmetry compression: kx>=0 conjugacy and equal ky^2+kz^2 modes,
including their full odd-cubic-grid multiplicities. No radial continuum grid.
External potential U(t)*X enters both constraints and force. Substrate time.
Run via reproduce.py single-mouth-probe --case NAME; no time limits.
"""
import argparse,hashlib,json,math,time
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parents[1]
CASES={}
for label,L,N,dt,end in [('primary',128,255,.1,100),('box',96,191,.1,80),('grid',128,191,.1,100),('dt',128,255,.05,100)]:
 for w in ([0,.3,.5,.7,1.] if label=='primary' else [0,.7] if label!='dt' else [.3,.5,.7,1.]):
  CASES[f'{label}-{w:g}']=dict(L=L,N=N,dt=dt,end=end,omega=w,U0=1e-6,ramp=20.)
def probe(t,c):
 T=c['ramp'];x=min(max(t/T,0.),1.)
 if 0<t<T:
  w=10*x**3-15*x**4+6*x**5
  wd=(30*x*x-60*x**3+30*x**4)/T
  wdd=(60*x-180*x*x+120*x**3)/T**2
 else:w=float(t>=T);wd=wdd=0.
 om=c['omega'];A=c['U0']
 if not om:return A*w,A*wd,A*wdd
 return (A*w*math.sin(om*t),A*(wd*math.sin(om*t)+om*w*math.cos(om*t)),
 A*((wdd-om*om*w)*math.sin(om*t)+2*om*wd*math.cos(om*t)))
class Wave:
 def __init__(self,c):
  self.c=c;self.V=c['L']**3;self.h=c['dt'];self.drop=.02;self.rho=self.cs=1.
  self.M=7/9*(6*math.pi*self.drop**2);self.X=self.v=self.t=0.
  n=(c['N']-1)//2;ints=np.arange(-n,n+1,dtype=np.int64)
  shells,mult=np.unique((ints[:,None]**2+ints[None,:]**2).ravel(),return_counts=True)
  kfac=2*np.pi/c['L'];kx=np.arange(n+1)*kfac
  self.k=kx[:,None];self.k2=self.k**2+shells[None,:]*kfac**2
  weight=np.ones(n+1);weight[1:]=2
  weights=weight[:,None]*mult[None,:]
  assert int(weights.sum())==c['N']**3
  self.g=np.exp(-self.k2/(2*np.pi))*np.sqrt(weights);self.g[0,0]=0.
  self.inv=np.zeros_like(self.k2);np.divide(1,self.k2,out=self.inv,where=self.k2>0)
  self.b=self.kernel(0.);self.J=self.inner(self.b,self.b*self.inv)
  self.D=self.drop/self.J;self.phi=self.D*self.b*self.inv;self.p=np.zeros_like(self.phi)
  self.grad=self.gradient(self.b,self.phi)
  assert self.h*np.sqrt(self.k2.max())<2
  self.meta=dict(J_box=self.J,D_static=self.D,M_body=self.M,represented_modes=c['N']**3,
   compressed_modes=int(self.k2.size),spectral_axis_tail=float(np.exp(-self.k.max()**2/np.pi)),
   memory_method='Exact degenerate-mode compression of odd cubic rFFT Galerkin; axial motion only')
 def inner(self,a,b):return float(np.vdot(a,b).real/self.V)
 def kernel(self,X):return self.g*np.exp(-1j*self.k*X)
 def gradient(self,b,phi):return -float(np.sum((np.conj(b)*phi).imag*self.k)/self.V)
 def instant(self):
  U,Ud,Udd=probe(self.t,self.c);g=self.gradient(self.b,self.phi);h=g-U
  curv=-float(np.sum((np.conj(self.b)*self.phi).real*self.k**2)/self.V)*self.v**2
  rhs=-self.inner(self.b,-self.k2*self.phi)-2*self.v*self.gradient(self.b,self.p)-curv+Udd*self.X+2*Ud*self.v
  D=rhs/(self.inner(self.b,self.b)+h*h/self.M)
  return D,D*h/self.M
 def step(self):
  h=self.h;tnew=self.t+h;U,Ud,_=probe(tnew,self.c);Uold=probe(self.t,self.c)[0]
  oldb=self.b;oldg=self.grad-Uold
  afree=self.phi+h*self.p-h*h/2*self.k2*self.phi;df=h*h/2*oldb
  xfree=self.X+h*self.v;dx=h*h/2*oldg/self.M;lam=self.D
  for it in range(12):
   xn=xfree+dx*lam;an=afree+lam*df;bn=self.kernel(xn)
   residual=self.inner(bn,an)-U*xn-self.drop;gn=self.gradient(bn,an)
   if abs(residual)<1e-14:break
   jac=self.inner(bn,df)+(gn-U)*dx;lam-=residual/jac
  else:raise RuntimeError(f'Position constraint failure {residual}')
  pn=self.p-h/2*self.k2*(self.phi+an)+h/2*lam*oldb
  vn=self.v+h/2*lam*oldg/self.M
  gd=self.inner(bn,pn)+(gn-U)*vn-Ud*xn
  endlam=-2*gd/h/(self.inner(bn,bn)+(gn-U)**2/self.M)
  pn+=h/2*endlam*bn;vn+=h/2*endlam*(gn-U)/self.M
  self.phi=an;self.p=pn;self.X=xn;self.v=vn;self.b=bn;self.grad=gn;self.D=endlam;self.t=tnew
  return abs(residual)
 def observe(self):
  D,acc=self.instant();self.D=D;U,Ud,_=probe(self.t,self.c)
  E=.5*self.M*self.v**2+.5/self.V*(np.vdot(self.p,self.p).real+np.sum(self.k2*np.abs(self.phi)**2))
  return dict(t=self.t,X=self.X,v=self.v,D=D,a=acc,Fext=-D*U,U=U,
   energy=float(E),external_power=D*Ud*self.X,
   constraint=self.inner(self.b,self.phi)-U*self.X-self.drop,
   velocity_constraint=self.inner(self.b,self.p)+(self.grad-U)*self.v-Ud*self.X)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--case',choices=CASES,required=True);args=ap.parse_args()
 cfg=CASES[args.case];wave=Wave(cfg);rows=[wave.observe()];work=0.;maxres=0.;start=time.monotonic()
 print(json.dumps({'case':args.case,'config':cfg,'preparation':wave.meta}),flush=True)
 for k in range(round(cfg['end']/cfg['dt'])):
  maxres=max(maxres,wave.step());r=wave.observe()
  work+=cfg['dt']*(rows[-1]['external_power']+r['external_power'])/2
  r['work']=work;r['energy_work_residual']=r['energy']-rows[0]['energy']-work
  rows.append(r)
  if k%100==99:
   print(json.dumps({'step':k+1,'t':r['t'],'energy_work_residual':r['energy_work_residual'],'constraint':r['constraint']}),flush=True)
  if not np.isfinite(r['energy']):raise FloatingPointError('Nonfinite energy')
 result=dict(case=args.case,config=cfg,preparation=wave.meta,rows=rows,maximum_position_residual=maxres,
 elapsed_seconds=time.monotonic()-start,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 scope='Post-baseline author experiment; axial fixed-width PDE with imposed probe, uniform periodic return')
 out=P/'calculations/single_mouth_runs';out.mkdir(exist_ok=True)
 (out/(args.case+'.json')).write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({'complete':args.case,'max_energy_work_residual':max(abs(r.get('energy_work_residual',0)) for r in rows),'max_position_residual':maxres}),flush=True)
if __name__=='__main__':main()
