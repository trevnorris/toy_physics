"""Refine a saved causal response with larger BDF2 grids and new Bromwich orders only."""
import argparse,json
from pathlib import Path
import numpy as np
import mpmath as mp
from path_a_stage1_a1_r2_response import Response
from path_a_stage1_a1_r2_fast_response import FastResponse,comp
from path_a_stage1_a1_metric_kernel import populations

def main():
 p=argparse.ArgumentParser();p.add_argument('--prior',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();old=json.loads(a.prior.read_text());mp.mp.dps=80;d=a.prior.parent;reg=old['scope']['regulator'];pop=old['scope']['population'];model=Response(reg,dict(populations())[pop],json.loads((d/'r2_outer.json').read_text()),pop);fast=FastResponse(model);out={}
 def val(o):return mp.mpc(o['real'],o['imag'])
 def enc(z):return {'real':mp.nstr(mp.re(z),65),'imag':mp.nstr(mp.im(z),65)}
 def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
 emit('scope',{'prior':str(a.prior),'regulator':reg,'population':pop,'unit_correction':'Numerical inverse of dimensionless K/(h Lambda^4) in omega/(c Lambda): G_ret=c/(h Lambda^3) times the saved dimensionless response.','method':'New independent extended-precision vectorized kernel for BDF2 refinements; only unconverged Bromwich orders are extended.','no_completed_inversion_replay':True})
 z=[mp.mpc(str(x),str(y)) for x,y in [(-1e-6,1e-7),(-.1,.03),(-1,.7),(3,.001),(20,1),(100,-50),(385,.1),(-384,.001),(1e5,3e5),(-1e8,1e7)]];values=fast.K([complex(v) for v in z])
 for i,v in enumerate(z):
  actual=model.K(mp.mpc(complex(v)));test=[mp.mpc(str(values[ch,i].real),str(values[ch,i].imag)) for ch in range(2)];emit('independent_evaluator_'+str(i),{'z':enc(mp.mpc(complex(v))),'differences':[enc(test[ch]-actual[ch]) for ch in range(2)],'relative':[mp.nstr(abs(test[ch]-actual[ch])/abs(actual[ch]),30) for ch in range(2)]})
 poles=[]
 for ch,c in enumerate(['FW','FR']):
  ps=[(val(r['z_over_Lambda2']),val(r['residue_times_hLambda2'])) for r in old['pole_catalog_'+c]['root_records']]
  if model.A:ps.append((mp.mpf(0),(2 if ch==0 else -1)/model.A))
  poles.append(ps)
 for ks in ['0.01','0.1','0.5','1','2','5']:
  k=mp.mpf(ks);T=mp.mpf(old['time_domain_k'+ks]['T_cLambda']);cq={}
  for N in [4096,16384,65536]:
   dt=T/N;rad=np.exp(-np.longdouble(22)/N);angles=-2j*np.longdouble(str(mp.pi))*np.arange(N//2+1,dtype=np.longdouble)/N;zeta=rad*np.exp(angles);p=(np.longdouble('1.5')-2*zeta+zeta*zeta/2)/np.longdouble(str(dt));z=-p*p-np.longdouble(ks)**2;v=fast.K(z,regular_inverse=True)
   for ch in range(2):
    for root,res in poles[ch]:v[ch]-=comp(res)/(z-comp(root))
   samples=np.empty((2,N),complex);samples[:,:N//2+1]=v;samples[:,N//2+1:]=np.conjugate(v[:,1:N//2][:,::-1]);coef=np.fft.ifft(samples,axis=1);rows=[]
   for frac in [1/32,1/16,1/8,1/4,1/2,3/4]:
    n=int(N*frac);scale=rad**(-n)/np.longdouble(str(dt));rows.append([{'real':str(coef[ch,n].real*scale),'imag':str(coef[ch,n].imag*scale)} for ch in range(2)])
   cq[N]=rows;emit('BDF2_k'+ks+'_N'+str(N),{'N':N,'dt':mp.nstr(dt,65),'continuum_rows':rows,'kernel_dtype':str(np.dtype(np.clongdouble)),'machine_epsilon':str(np.finfo(np.longdouble).eps),'FFT_dtype':'complex128','aliasing_radius_power_N':str(rad**N)})
  def remainder(p,ch):
   zz=-p*p-k*k;return 1/model.K(zz)[ch]-model.contact[ch]-sum(res/(zz-root) for root,res in poles[ch])
  for j,frac in enumerate([mp.mpf(1)/32,mp.mpf(1)/16,mp.mpf(1)/8,mp.mpf(1)/4,mp.mpf(1)/2,mp.mpf(3)/4]):
   t=T*frac
   for ch,c in enumerate(['FW','FR']):
    cmp=old['comparison_k'+ks+'_'+c+'_t'+str(j)];previous=val(old['Bromwich_k'+ks+'_'+c+'_t'+str(j)+'_degree80']['continuum']);delta=abs(val(cmp['Bromwich_degree_difference']));degree=80
    if delta>mp.mpf('1e-18')*(1+abs(previous)):
     for degree in [128,192,256,384,512,768,1024]:
      mp.mp.dps=80;model.K.cache_clear();now=mp.invertlaplace(lambda p:remainder(p,ch),t,method='dehoog',degree=degree);delta=abs(now-previous);emit('Bromwich_k'+ks+'_'+c+'_t'+str(j)+'_degree'+str(degree),{'t_cLambda':mp.nstr(t,65),'continuum':enc(now),'previous_order_difference':mp.nstr(delta,65)});previous=now
      if delta<mp.mpf('1e-18')*(1+abs(now)):break
    v1=val(cq[16384][j][ch]);v2=val(cq[65536][j][ch]);emit('comparison_k'+ks+'_'+c+'_t'+str(j),{'Bromwich_degree':degree,'Bromwich_order_difference':mp.nstr(delta,65),'continuum_Bromwich':enc(previous),'CQ_65536_minus_Bromwich':enc(v2-previous),'CQ_65536_minus_16384':enc(v2-v1),'continuum_scale':mp.nstr(abs(previous),65)})
 emit('coverage',{'k_values':6,'channels':2,'new_BDF2_grids':[4096,16384,65536],'interpretation':'Saved raw order/grid differences determine achieved accuracy; no desired response shape is imposed.'})

if __name__=='__main__':main()
