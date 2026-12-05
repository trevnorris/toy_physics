#!/usr/bin/env python3
"""New Euclidean/spectral R3-smooth grids with high KK modes and infinite-tail completion."""
import argparse,json
from pathlib import Path
import numpy as np
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import beta_weights
from path_a_stage1_a1_r3_smooth_response import SmoothTower

def main():
 p=argparse.ArgumentParser();p.add_argument('--spectrum',type=Path,required=True);p.add_argument('--axis',type=Path,required=True);p.add_argument('--spectral',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=55;sp=json.loads(a.spectrum.read_text());axis=json.loads(a.axis.read_text());spectral=json.loads(a.spectral.read_text());out={};eps=sp['scope']['epsilon'];qrows=axis['R2b2_Pop-S0_m0_axis']['rows'];qvalues=[float(row['Q2_over_Lambda2']) for row in qrows]
 def enc(z):return {'real':str(np.longdouble(np.real(z))),'imag':str(np.longdouble(np.imag(z)))}
 def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
 emit('scope',{'epsilon':eps,'cutoff':'Lambda_R3=kappa','window':'(1-exp(-s*kappa^2))^2','zero_mode_reuse':[str(a.axis),str(a.spectral)],'KK_tail':'All n>2048 completed by the midpoint of the proven lower/upper comparison quadratics. The complex tail error bound is saved separately.','continuum_estimates':'Fourth-order Richardson estimates from distinct new factorized-FD meshes. These are numerical estimates, never called exact continuum eigenvalues. Mesh-pair differences and the original variational spectral bounds remain separate error information.','spectral_convention':'rho=-Im(1/K)/pi=Im(K)/(pi |K|^2). Physical upper cut banks use exact threshold square roots; no finite i-epsilon is substituted.'})
 estimates={}
 for N in [32768,65536]:
  coarse=np.array(sp['spectrum_N'+str(N//2)]['lambda_over_kappa2'],dtype=np.longdouble);fine=np.array(sp['spectrum_N'+str(N)]['lambda_over_kappa2'],dtype=np.longdouble);lam=(4*fine-coarse)/3;tower=SmoothTower(lam,eps);estimates[N]=lam
  emit('Richardson_N'+str(N),{'formula':'(4 lambda_h-lambda_2h)/3','positive_lambda_over_kappa2':[str(x) for x in lam],'tail_lower_coefficients':[mp.nstr(x,50) for x in tower.lower],'tail_upper_coefficients':[mp.nstr(x,50) for x in tower.upper],'tail_center_coefficients':[mp.nstr(x,50) for x in tower.center]})
  if N==65536:emit('Richardson_refinement',{'positive_mode_difference':[str(x) for x in lam-estimates[32768]],'max_abs':str(np.max(np.abs(lam-estimates[32768]))),'max_relative':str(np.max(np.abs((lam-estimates[32768])/lam)))})
  masters={};eh={}
  for mass in ['0','0.01','0.1','0.5']:
   m2=mp.mpf(mass)**2;eh[mass]=t_mp=tower.I1(m2);ehlo=tower.tail_I1(m2,'upper');ehhi=tower.tail_I1(m2,'lower');emit('EH_mass'+mass+'_N'+str(N),{'positive_KK_moment':mp.nstr(t_mp,50),'tail_I1_comparison_enclosure':[mp.nstr(mp.re(ehlo),50),mp.nstr(mp.re(ehhi),50)]});rows=[]
   for index,q in enumerate(qvalues):
    eucl,ee=tower.moments(m2,mp.mpf(-q));cut,ec=tower.moments(m2,mp.mpf(q));imag,closed=tower.cut_imag_moments(m2,q);cut=np.real(cut)+1j*imag;bound=tower.tail_error(m2,q);row={'Q2_or_s_over_kappa2':str(q),'Euclidean_moments':[enc(x) for x in eucl],'cut_moments':[enc(x) for x in cut],'tail_complex_moment_error_bound_l0':mp.nstr(bound,40),'tail_quadrature_error_estimates':[ee,ec],'omitted_thresholds_above_s':bool(closed)};rows.append(row)
    emit('master_mass'+mass+'_N'+str(N)+'_q'+str(index),row)
    if not closed:raise RuntimeError('A tail threshold has entered the requested spectral range; raw operands preserved.')
   masters[mass]=rows
  for name,species in populations():
   mass=species[0][2];ap=0;wp=[0,0,0];rp=[0,0,0]
   for spin,xi,m,n in species:
    aa,w,r=beta_weights(spin,xi);multi=n*(2 if spin=='Dirac' else 1);ap+=multi*aa;wp=[v+multi*x for v,x in zip(wp,w)];rp=[v+multi*x for v,x in zip(rp,r)]
    if spin=='Maxwell':
     aa,w,r=beta_weights('scalar','0');ap+=n*aa;wp=[v+n*x for v,x in zip(wp,w)];rp=[v+n*x for v,x in zip(rp,r)]
   Aplus=np.longdouble(str(mp.mpf(ap.numerator)/ap.denominator*eh[mass]));w=np.array([np.longdouble(x.numerator)/x.denominator if hasattr(x,'numerator') else x for x in wp]);r=np.array([np.longdouble(x.numerator)/x.denominator if hasattr(x,'numerator') else x for x in rp]);ar=axis['R2b2_'+name+'_axis'];sr=spectral[name+'_raw'];Atotal=np.longdouble(ar['A_over_hLambda2'])+Aplus;rows=[]
   def val(x):return np.clongdouble(np.longdouble(x['real'])+1j*np.longdouble(x['imag']))
   for idx,q0 in enumerate(qvalues):
    q=np.longdouble(q0);mo=masters[mass][idx];me=np.array([val(x) for x in mo['Euclidean_moments']]);ms=np.array([val(x) for x in mo['cut_moments']]);zero=ar['rows'][idx];e2=val(zero['K2_E_over_hLambda4'])+q*Aplus/2-q*q*np.sum(w*me);e0=val(zero['K0s_E_over_hLambda4'])+q*Aplus+6*q*q*np.sum(r*me);zr=sr['rows'][idx];two=np.clongdouble(np.longdouble(zr['spin2']['K_real_over_hLambda4'])+1j*np.longdouble(zr['spin2']['K_imag_over_hLambda4']))+q*Aplus/2+q*q*np.sum(w*ms);zero0=np.clongdouble(np.longdouble(zr['spin0']['K_real_over_hLambda4'])+1j*np.longdouble(zr['spin0']['K_imag_over_hLambda4']))-q*Aplus+6*q*q*np.sum(r*ms);rho=[np.imag(k)/(np.longdouble(str(mp.pi))*abs(k)**2) if np.imag(k)!=0 else np.longdouble(0) for k in [two,zero0]];rows.append({'Q2_or_s_over_kappa2':str(q),'K2_E':enc(e2),'K0s_E':enc(e0),'K2_upper_bank':enc(two),'K0s_upper_bank':enc(zero0),'rho2':str(rho[0]),'rho0s':str(rho[1])})
   emit('population_'+name+'_N'+str(N),{'A_over_hkappa2':str(Atotal),'positive_tower_A1':str(ap),'positive_tower_beta_W':list(map(str,wp)),'positive_tower_beta_R':list(map(str,rp)),'rows':rows})
 emit('coverage',{'populations':16,'grid_points':len(qvalues),'Richardson_mesh_pairs':[[16384,32768],[32768,65536]],'positive_modes':2048,'tail':'Infinite, analytically completed and bounded.','limitations':'These grids are continuum estimates with mesh and tail errors; they do not alone establish a global complex pole census or a dispersion sum rule.'})

if __name__=='__main__':main()
