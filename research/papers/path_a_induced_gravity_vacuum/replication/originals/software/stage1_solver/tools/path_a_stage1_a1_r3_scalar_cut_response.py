"""Independent cut-integral controls for the scalar FW causal response.

Saved refined eigenvalues plus the complete positive quadratic tail define the
comparison model. Abel damping makes the cut integral absolutely convergent;
its omitted high-frequency part is bounded by Stieltjes positivity. The Abel
limit is compared numerically, never silently equated to a finite cutoff.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
import mpmath as mp
from path_a_stage1_a1_r3_stable_euclidean import StableTower,i1_array,zero_beta_integrals
ld=np.longdouble;cld=np.clongdouble
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
class CutKernel:
 def __init__(self,lam,eps):
  self.lam=np.asarray(lam,dtype=ld);self.tail=StableTower(self.lam,eps,64);self.I=ld(str(2*mp.log(2)))+self.tail.I1(np.array([0],dtype=ld))[0];self.A=self.I/6;self.R0=2/self.A
  self.mom=np.array([mp.factorial(n)/(2**n*math.prod(5+2*j for j in range(n+1))) for n in range(25)],dtype=ld)
  xn,wn=np.polynomial.legendre.leggauss(32);self.beta=(np.asarray(xn,dtype=ld)+1)/2;self.bweight=np.asarray(wn,dtype=ld)*self.beta**4/48
  self.suffix=np.zeros((25,len(lam)+1),dtype=ld);x=self.lam
  self.suffix[0,:-1]=np.cumsum((np.log1p(1/(x*(x+2)))/120)[::-1])[::-1]
  for n in range(1,25):
   low=x<=1000;factor=np.empty_like(x);factor[low]=1-2*np.exp(-n*np.log1p(1/x[low]))+np.exp(-n*np.log1p(2/x[low]));h=1/x[~low]
   factor[~low]=sum(ld((-1)**j*math.comb(n+j-1,j)*(2**j-2))*h**j for j in range(2,15));term=self.mom[n]*factor/(24*n*x**n);self.suffix[n,:-1]=np.cumsum(term[::-1])[::-1]
 def Kcut(self,s):
  s=ld(s);active=int(np.searchsorted(self.lam,2*s,side='right'));C=(-np.log(s)/5+ld(46)/75+1j*ld(str(mp.pi))/5)/24;imag=ld(1)/5
  for shift,weight in [(0,1),(1,-2),(2,1)]:
   x=self.lam[:active]+shift;b=np.sqrt(np.asarray(1-4*x/s,dtype=cld));lr=np.log(s/x)-1j*ld(str(mp.pi))+2*np.log((1+b)/2);C+=weight*np.sum(-(np.log(x)+b**5*lr-2*(ld(1)/5+b*b/3+b**4))/5)/24
   if shift:
    xx=ld(shift);bb=np.sqrt(cld(1-4*xx/s));lr0=np.log(s/xx)-1j*ld(str(mp.pi))+2*np.log((1+bb)/2);C+=weight*(-(np.log(xx)+bb**5*lr0-2*(ld(1)/5+bb*bb/3+bb**4))/5)/24
   # Exact cut primitive, evaluated separately from the real logarithms.
   allx=np.concatenate((np.array([shift],dtype=ld),self.lam[:active]+shift));openx=allx[4*allx<s];bb=np.sqrt(1-4*openx/s)
   if shift==0:imag=ld(0)
   imag+=weight*np.sum(bb**5)/5
  C+=np.polynomial.polynomial.polyval(s,self.suffix[:,active]);x=-s*(1-self.beta*self.beta)/4;p=self.tail.powers(x,[2,3,4,5]);C+=np.sum(self.bweight*(p[2]-2*p[3]+ld(7)*p[4]/2-6*p[5]));C=np.real(C)+1j*ld(str(mp.pi))*imag/24
  return s*(self.A/2+s*C)
 def euclidean(self,q,order=48):
  q=ld(q);mom=zero_beta_integrals(q,0,order)+self.tail.beta_integrals(q,0,order);return q*mom[3]/4
 def analytic_tail_controls(self,smax):
  a,b,c,J=map(mp.mpf,map(str,[self.tail.a,self.tail.b,self.tail.c,self.tail.J]));minimum=a*J**2/6+c-mp.mpf(str(smax))/4;ae=a+min(mp.mpf(0),c-mp.mpf(str(smax))/4)/J**2
  geom=mp.mpf(31)/3*(J**-12+J**-11/11)/(120*ae**6)
  return {'quadratic_tail_Cauchy_domain_margin':mp.nstr(minimum,80),'I0_tail_geometric_curvature_remainder':mp.nstr(geom,80),'qualification':'Analytic geometric remainder only; Euler-Maclaurin, floating-point and beta quadrature controls remain separate.'}
def main():
 p=argparse.ArgumentParser();p.add_argument('--mesh',type=int,default=32768);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=80;grid=json.loads((D/'r3_smooth_grid_eps0p1.json').read_text());model=CutKernel(grid[f'Richardson_N{a.mesh}']['positive_lambda_over_kappa2'],'0.1');out={};journal=a.output.with_suffix('.raw.jsonl').open('x')
 def emit(k,v):
  out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
 def checkpoint():a.output.write_text(json.dumps(out,indent=2)+'\n')
 emit('scope',{'mesh':a.mesh,'epsilon':'0.1','population':'Pop-S0_m0','channel':'FW','A':str(model.A),'origin_residue':str(model.R0),'method':'Direct exact-bank spectral quadrature, independent of Bromwich inversion. Negative-time support follows from the separately proved Stieltjes retarded representation. Positive time uses an explicit Abel factor exp(-eta sqrt(s)); no finite eta is called the original response.','quadratic_tail_controls':model.analytic_tail_controls(1000000),'total_continuum_error_certified':False})
 for s in ['0.03','0.7','7','37','301','3017','30017','300017','1000000']:
  v=model.Kcut(s);emit('kernel_s'+s,{'s':s,'K_real':str(np.real(v)),'K_imag':str(np.imag(v)),'rho':str(np.imag(v)/(ld(str(mp.pi))*abs(v)**2))})
 qs=np.array([ld('.01'),ld(1),ld(100),ld(10000)]);ks=np.array([ld('.01'),ld('.1'),ld('.5'),ld(1),ld(2),ld(5)]);ts=np.array([ld(1),ld(3),ld(10)]);etas=np.array([ld('.08'),ld('.06'),ld('.04'),ld('.03'),ld('.02'),ld('.01')]);S=ld(1000000);U=ld(1000)
 FS=1/model.euclidean(S)-model.R0/S;FSref=1/model.euclidean(S,64)-model.R0/S
 emit('tail_bound_raw',{'S':str(S),'reference_Freg_S':str(FS),'beta_order_difference':str(FSref-FS),'dispersion_tail_upper':list(map(str,2*S*FS/(qs+S))),'Abel_time_tail_upper':list(map(str,2*U*np.exp(-etas*U)*FS)),'proof':'For positive spectral measure and s>=S, (S+s)/(q+s)<=2S/(q+S). If eta sqrt(S)>=2, (S+s)exp(-eta sqrt(s))/sqrt(s+k^2)<=2sqrt(S)exp(-eta sqrt(S)). Multiply by the complete Stieltjes integral Freg(S). These are reference-model component bounds, with numerical Freg controls shown separately.'});checkpoint()
 thresholds=np.sqrt(4*np.concatenate([np.array([0,1,2],dtype=ld),model.lam,model.lam+1,model.lam+2]));edges=sorted(set([ld(0),U,*[x for x in thresholds if 0<x<U]]));pieces=[]
 for l,r in zip(edges[:-1],edges[1:]):
  n=max(1,int(np.ceil((r-l)*max(ts)/np.pi)));pieces.extend((l+(r-l)*j/n,l+(r-l)*(j+1)/n) for j in range(n))
 for order in [12,24]:
  xn,wn=np.polynomial.legendre.leggauss(order);xn=np.asarray(xn,dtype=ld);wn=np.asarray(wn,dtype=ld);disp=np.zeros(len(qs),dtype=ld);time=np.zeros((len(etas),len(ks),len(ts)),dtype=ld);rhomin=ld(np.inf);rhomax=ld(0)
  for j,(l,r) in enumerate(pieces):
   nodes=(l+r)/2+(r-l)/2*xn;weights=(r-l)/2*wn
   for u,w in zip(nodes,weights):
    v=model.Kcut(u*u);rho=np.imag(v)/(ld(str(mp.pi))*abs(v)**2);rhomin=min(rhomin,rho);rhomax=max(rhomax,rho);dsweight=2*u*w*rho;disp+=dsweight/(qs+u*u);freq=np.sqrt(ks*ks+u*u);time-=dsweight*np.exp(-etas*u)[:,None,None]*np.sin(freq[:,None]*ts[None,:])[None,:,:]/freq[None,:,None]
   if j%100==0:emit(f'order{order}_panel{j}',{'upper_frequency':str(r),'partial_dispersion':list(map(str,disp)),'partial_Abel_cut':time.astype(str).tolist(),'minimum_sampled_rho':str(rhomin),'maximum_sampled_rho':str(rhomax)});checkpoint()
  origin=-model.R0*np.sin(ks[:,None]*ts[None,:])/ks[:,None];target=np.array([1/model.euclidean(q)-model.R0/q for q in qs]);full=time+origin[None,:,:]
  emit(f'order{order}_result',{'q':list(map(str,qs)),'dispersion_integral_0_S':list(map(str,disp)),'full_Freg_q':list(map(str,target)),'missing_dispersion':list(map(str,target-disp)),'k':list(map(str,ks)),'times':list(map(str,ts)),'eta':list(map(str,etas)),'cut_response':time.astype(str).tolist(),'full_Abel_response':full.astype(str).tolist(),'minimum_sampled_rho':str(rhomin),'maximum_sampled_rho':str(rhomax),'panels':len(pieces)});checkpoint()
 emit('coverage',{'quadrature_orders':[12,24],'momentum_values':6,'positive_times':3,'Abel_parameters':6,'Abel_limit_identified_with_original':False,'independent_kernel_check_pending':True,'Stage_A1_complete':False});checkpoint();journal.close()
if __name__=='__main__':main()
