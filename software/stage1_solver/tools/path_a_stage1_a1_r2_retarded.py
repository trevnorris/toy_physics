#!/usr/bin/env python3
"""Causal inverse: pole-subtracted Bromwich and independent BDF2 convolution quadrature."""
import argparse,json
from pathlib import Path
import mpmath as mp
import numpy as np
from path_a_stage1_a1_r2_response import Response
from path_a_stage1_a1_metric_kernel import populations

def main():
 p=argparse.ArgumentParser();p.add_argument('--regulator',required=True);p.add_argument('--population',required=True);p.add_argument('--outer',type=Path,required=True);p.add_argument('--catalog',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=60
 model=Response(a.regulator,dict(populations())[a.population],json.loads(a.outer.read_text()),a.population);catalog=json.loads(a.catalog.read_text());out={};poles=[]
 def enc(x):return {'real':mp.nstr(mp.re(x),50),'imag':mp.nstr(mp.im(x),50)}
 def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
 for ch,c in enumerate(['FW','FR']):
  row=catalog[a.regulator+'_'+a.population+'_'+c+'_physical_catalog'];emit('pole_catalog_'+c,row)
  if not row['count_matches']:raise RuntimeError('Incomplete physical pole catalog')
  ps=[(mp.mpc(r['z_over_Lambda2']['real'],r['z_over_Lambda2']['imag']),mp.mpc(r['residue_times_hLambda2']['real'],r['residue_times_hLambda2']['imag'])) for r in row['root_records']]
  if model.A:ps.append((mp.mpf(0),(2 if ch==0 else -1)/model.A))
  poles.append(ps)
 emit('scope',{'regulator':a.regulator,'population':a.population,'time_unit':'1/(c Lambda)','response_unit':'1/(h c?); numerical inverse of dimensionless K/hLambda^4 in omega/(cLambda), so G_ret=(c/(h Lambda^3))*g_ret.','transform':'F(p)=1/K(-p^2-k^2). Constant G(infinity) is a delta(t) contact. All counted simple physical poles are subtracted analytically, then restored as -R sin(sqrt(k^2+z_p)t)/sqrt(k^2+z_p).','independent_time_discretization':'BDF2 convolution quadrature uses the causal derivative symbol (3/2-2 zeta+zeta^2/2)/dt and independent FFT coefficient extraction.','negative_time':{'samples':['-100','-1','-0.01'],'values':['0','0','0'],'reason':'Close the Bromwich contour to the right for t<0. R2 inverse grows at most polynomially, and the chosen full contour lies above every counted pole. The CQ generating series has no negative-time coefficients.'},'A_over_hLambda2':mp.nstr(model.A,50),'contact_coefficients':[enc(c) for c in model.contact]})
 for ks in ['0.01','0.1','0.5','1','2','5']:
  k=mp.mpf(ks);growth=max([mp.mpf(0),*[abs(mp.im(mp.sqrt(k*k+z))) for ps in poles for z,res in ps]]);T=min(20/k,30/growth) if growth else 20/k
  def pole_time(t,ch):
   ans=mp.mpc(0)
   for z,res in poles[ch]:
    w=mp.sqrt(k*k+z);ans-=res*(t if w==0 else mp.sin(w*t)/w)
   return ans
  def remainder(p,ch):
   z=-p*p-k*k
   return 1/model.K(z)[ch]-model.contact[ch]-sum(res/(z-root) for root,res in poles[ch])
  emit('time_domain_k'+ks,{'k_over_Lambda':ks,'T_cLambda':mp.nstr(T,50),'max_pole_growth_rate':mp.nstr(growth,50),'full_Bromwich_abscissa_over_cLambda':mp.nstr(growth+4/T,50),'subtracted_remainder_abscissa':'Positive de Hoog abscissa; its remaining continuum singularities lie on Re(p)=0.','massless_dispersion':{'omega_plus_over_cLambda':ks,'omega_minus_over_cLambda':'-'+ks,'Einstein_simple_pole':bool(model.A)}})
  cq={}
  for N in [512,1024]:
   mp.mp.dps=45;dt=T/N;radius=mp.exp(-18/mp.mpf(N));samples=np.zeros((2,N),complex)
   for j in range(N//2+1):
    zeta=radius*mp.exp(-2j*mp.pi*j/N);p=(mp.mpf('1.5')-2*zeta+zeta*zeta/2)/dt
    for ch in range(2):
     samples[ch,j]=complex(remainder(p,ch))
     if j not in [0,N//2]:samples[ch,N-j]=samples[ch,j].conjugate()
   coefficients=np.fft.ifft(samples,axis=1);rows=[]
   for frac in [1/32,1/16,1/8,1/4,1/2,3/4]:
    n=int(N*frac);t=dt*n;cont=[mp.mpc(coefficients[ch,n].real,coefficients[ch,n].imag)*radius**(-n)/dt for ch in range(2)];row={'fraction_of_T':str(frac),'t_cLambda':mp.nstr(t,50),'continuum':[enc(v) for v in cont],'full':[enc(cont[ch]+pole_time(t,ch)) for ch in range(2)]};rows.append(row)
   cq[N]=rows;emit('BDF2_k'+ks+'_N'+str(N),{'N':N,'dt':mp.nstr(dt,50),'Cauchy_radius':mp.nstr(radius,50),'aliasing_radius_power_N':mp.nstr(radius**N,50),'rows':rows,'evaluation_dps':45,'FFT_dtype':'complex128; discretization/refinement is independent of the arbitrary-precision Bromwich inversion.'})
  for idx,frac in enumerate([mp.mpf(1)/32,mp.mpf(1)/16,mp.mpf(1)/8,mp.mpf(1)/4,mp.mpf(1)/2,mp.mpf(3)/4]):
   t=T*frac
   for ch,c in enumerate(['FW','FR']):
    values=[]
    for degree in [48,80]:
     mp.mp.dps=60;model.K.cache_clear();v=mp.invertlaplace(lambda p:remainder(p,ch),t,method='dehoog',degree=degree);values.append(v);emit('Bromwich_k'+ks+'_'+c+'_t'+str(idx)+'_degree'+str(degree),{'t_cLambda':mp.nstr(t,50),'degree':degree,'continuum':enc(v),'exact_poles':enc(pole_time(t,ch)),'full':enc(v+pole_time(t,ch))})
    def read(v):return mp.mpc(v['real'],v['imag'])
    x=read(cq[512][idx]['continuum'][ch]);y=read(cq[1024][idx]['continuum'][ch]);emit('comparison_k'+ks+'_'+c+'_t'+str(idx),{'Bromwich_degree_difference':enc(values[1]-values[0]),'BDF2_refinement_difference':enc(y-x),'BDF2_minus_Bromwich':enc(y-values[1]),'continuum_scale':mp.nstr(abs(values[1]),50)})
 emit('coverage',{'k_values':6,'channels':2,'negative_time_causal_support':'Exact contour argument and one-sided CQ support; no acausal pole removal was used.','late_time_classification':'Use max_pole_growth_rate and the saved traces. Adjacent-sheet poles are not inserted into this physical-sheet inversion.'})

if __name__=='__main__':main()
