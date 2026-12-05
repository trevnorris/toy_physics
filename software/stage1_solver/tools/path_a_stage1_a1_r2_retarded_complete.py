#!/usr/bin/env python3
"""Physical R2 retarded response: direct Bromwich samples and refined causal CQ traces."""
import argparse,json,math
from pathlib import Path
import numpy as np
from scipy.fft import ifft
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_response import Response,numeric,rat
from path_a_stage1_a1_r2_fast_response import comp
from path_a_stage1_a1_r2_time_evaluator import TimeEvaluator

def main():
 p=argparse.ArgumentParser();p.add_argument('--regulator',required=True);p.add_argument('--population',required=True);p.add_argument('--catalog',type=Path,required=True);p.add_argument('--outer',type=Path,required=True);p.add_argument('--extended',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=80;model=Response(a.regulator,dict(populations())[a.population],json.loads(a.outer.read_text()),a.population);ext=json.loads(a.extended.read_text());catalog=json.loads(a.catalog.read_text());out={}
 def enc(z):return {'real':mp.nstr(mp.re(z),65),'imag':mp.nstr(mp.im(z),65)}
 def val(z):return mp.mpc(z['real'],z['imag'])
 def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
 poles=[];origin=[[],[]]
 for ch,c in enumerate(['FW','FR']):
  row=catalog[a.regulator+'_'+a.population+'_'+c+'_physical_catalog'];emit('physical_catalog_'+c,row)
  if not row['count_matches']:raise RuntimeError('Unreconciled pole count')
  poles.append([(val(r['z_over_Lambda2']),val(r['residue_times_hLambda2'])) for r in row['root_records']])
 if model.A:origin=[[(1,2/model.A)],[(1,-1/model.A)]]
 else:
  # Evaluate the already independently derived infrared Laurent coefficients.
  # For a single conformal scalar W_beta4=Ca/24, hence Ca=24*W_beta4.
  sums=[sum(24*rat(ps[0][2])*rat(m)**(-j) for m,ps in model.entries.items() if m) for j in [1,2,3]]
  S1,S2,S3=sums;has_massless=0 in model.entries
  if has_massless:origin[1]=[(2,mp.mpf(-180)),(1,-mp.mpf(180)*S1/7)]
  else:
   B0=-sum(24*rat(ps[0][2])*mp.log(rat(m)) for m,ps in model.entries.items());origin[0]=[(2,120/B0),(1,-mp.mpf(60)*S1/(7*B0*B0))];origin[1]=[(3,1260/S1),(2,-210*S2/(S1*S1)),(1,1260*(-S3/(33*S1)+S2*S2/(36*S1*S1))/S1)]
 fast=TimeEvaluator(model,ext,origin)
 emit('scope',{'regulator':a.regulator,'population':a.population,'unit':'G_ret=c/(h Lambda^3) times the dimensionless inverse reported here, with h=hbar*c/(32*pi^2).','t_unit':'1/(c Lambda)','pole_separation':'All independently counted physical simple poles and available exact massless Laurent terms are subtracted and restored analytically. No pole is removed or moved.','delta_contact':[enc(x) for x in model.contact],'origin_Laurent_terms':[[{'order':n,'coefficient':enc(c)} for n,c in row] for row in origin],'causality':{'negative_times':['-100','-1','-0.01'],'values':['0','0','0'],'reason':'R2 is polynomially bounded on a full Bromwich contour to the right of its finite pole set. Closing right for t<0 gives zero; CQ has only nonnegative generating-series coefficients.'},'numerics':'Direct arbitrary-precision de Hoog inversion at early/intermediate times; independent BDF2 CQ on refined causal grids through the late-time window. Error estimates are observed order, grid, and extraction-radius differences.'})
 # Numeric evaluator comparison is emitted before using it in time quadrature.
 points=[mp.mpc('-.001','.0002'),mp.mpc('-1','.7'),mp.mpc('3','.01'),mp.mpc('385','.1'),mp.mpc('100000','300000')];vv=fast.K([complex(z) for z in points])
 for j,z in enumerate(points):
  actual=model.K(mp.mpc(complex(z)));emit('fast_evaluator_'+str(j),{'z':enc(mp.mpc(complex(z))),'relative_differences':[mp.nstr(abs(mp.mpc(str(vv[ch,j].real),str(vv[ch,j].imag))-actual[ch])/abs(actual[ch]),35) for ch in range(2)]})
 for ks in ['0.01','0.1','0.5','1','2','5']:
  k=mp.mpf(ks);growth=max([mp.mpf(0),*[abs(mp.im(mp.sqrt(k*k+z))) for ps in poles for z,c in ps]]);T=min(20/k,30/growth) if growth else 20/k
  def origin_time(n,t):
   x=k*t
   if n==1:return -mp.sin(x)/k
   if n==2:return (mp.sin(x)-x*mp.cos(x))/(2*k**3)
   return (-3*mp.sin(x)+3*x*mp.cos(x)+x*x*mp.sin(x))/(8*k**5)
  def exact_time(t,ch):
   ans=sum(c*origin_time(n,t) for n,c in origin[ch])
   for root,res in poles[ch]:
    w=mp.sqrt(k*k+root);ans-=res*(t if w==0 else mp.sin(w*t)/w)
   return ans
  def remainder(p,ch):
   z=-p*p-k*k;return 1/model.K(z)[ch]-model.contact[ch]-sum(res/(z-root) for root,res in poles[ch])-sum(c/z**n for n,c in origin[ch])
  emit('time_window_k'+ks,{'k_over_Lambda':ks,'T_cLambda':mp.nstr(T,65),'max_pole_growth':mp.nstr(growth,65),'full_Bromwich_abscissa':mp.nstr(growth+4/T,65),'massless_frequency_pair':['-'+ks,ks],'simple_Einstein_pole':bool(model.A)})
  Ns=[4096,16384,65536] if T<=20 else [16384,65536,262144];cqs={}
  for N,radius_power in [(N,18) for N in Ns]+[(Ns[-1],14)]:
   dt=T/N;radius=np.exp(-np.longdouble(radius_power)/N);zeta=radius*np.exp(-2j*np.longdouble(str(mp.pi))*np.arange(N//2+1,dtype=np.longdouble)/N);pp=(np.longdouble('1.5')-2*zeta+zeta*zeta/2)/np.longdouble(str(dt));zz=-pp*pp-np.longdouble(ks)**2;values=fast.regular(zz)
   for ch in range(2):
    for root,res in poles[ch]:values[ch]-=comp(res)/(zz-comp(root))
   samples=np.empty((2,N),dtype=np.clongdouble);samples[:,:N//2+1]=values;samples[:,N//2+1:]=np.conjugate(values[:,1:N//2][:,::-1]);coeff=ifft(samples,axis=1);rows=[]
   for frac in [1/64,1/32,1/16,1/8,1/4,1/2,3/4]:
    n=int(N*frac);t=dt*n;factor=radius**(-n)/np.longdouble(str(dt));cont=[mp.mpc(str(coeff[ch,n].real*factor),str(coeff[ch,n].imag*factor)) for ch in range(2)];rows.append({'t_cLambda':mp.nstr(t,65),'continuum':[enc(v) for v in cont],'full':[enc(cont[ch]+exact_time(t,ch)) for ch in range(2)]})
   tag=str(N)+'_radius'+str(radius_power);cqs[tag]=rows;emit('BDF2_k'+ks+'_'+tag,{'N':N,'dt':mp.nstr(dt,65),'radius_power':radius_power,'dtype':str(samples.dtype),'rows':rows})
  for j in range(7):emit('CQ_comparison_k'+ks+'_t'+str(j),{'grid_difference':[enc(val(cqs[str(Ns[-1])+'_radius18'][j]['continuum'][ch])-val(cqs[str(Ns[-2])+'_radius18'][j]['continuum'][ch])) for ch in range(2)],'radius_difference':[enc(val(cqs[str(Ns[-1])+'_radius18'][j]['continuum'][ch])-val(cqs[str(Ns[-1])+'_radius14'][j]['continuum'][ch])) for ch in range(2)]})
  times=sorted(set([min(mp.mpf('.1'),T/16),min(mp.mpf(1),T/8),min(mp.mpf(3),T/4),min(mp.mpf(10),T/2)]));maxfrequency=mp.sqrt(k*k+4*rat(max(model.entries)))
  for j,t in enumerate(times):
   base=max(80,int(mp.ceil(t*maxfrequency/mp.pi))+80)
   for ch,c in enumerate(['FW','FR']):
    previous=None
    for degree in [base,base+48,base+96,base+192]:
     mp.mp.dps=80;model.K.cache_clear();v=mp.invertlaplace(lambda p:remainder(p,ch),t,method='dehoog',degree=degree);delta=None if previous is None else abs(v-previous);emit('Bromwich_k'+ks+'_'+c+'_t'+str(j)+'_degree'+str(degree),{'t_cLambda':mp.nstr(t,65),'degree':degree,'continuum':enc(v),'restored_poles':enc(exact_time(t,ch)),'full':enc(v+exact_time(t,ch)),'order_difference':None if delta is None else mp.nstr(delta,65)})
     previous=v
     if delta is not None and delta<mp.mpf('1e-18')*(1+abs(v)):break
 emit('coverage',{'k_values':6,'channels':2,'CQ_time_points_per_grid':7,'Bromwich_time_points_per_k':4,'late_time':'Use saved traces, refinement differences, and the exact finite pole growth rates. Higher-order origin singularities are restored explicitly when present.'})

if __name__=='__main__':main()
