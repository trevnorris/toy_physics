#!/usr/bin/env python3
"""New optical convergence observables and finite-size/RN ablation comparisons."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from path_b_b3_geodesics import Geometry
from path_b_b3_common import BASE,emit,clean
class RNReference(Geometry):
 def metric(self,r):
  r=np.asarray(r);F=1-2*self.m/r+self.q2/r**2;return F,F
 def null(self,b,outer,tol):
  # The vacuum ablation can contain a horizon where the physical defect has
  # a regular core. Bracket the outer scattering root outside its photon sphere.
  disc=9*self.m*self.m-8*self.q2
  left=(3*self.m+np.sqrt(disc))/2 if disc>=0 else .02*b
  r0=brentq(lambda r:r/np.sqrt(self.metric(r)[0])-b,left*(1+1e-10),2*b,xtol=2e-13,rtol=2e-14);end=np.arccos(r0/outer)
  def integrand(th,clock):
   c=np.cos(th);r=r0/c;F=self.metric(r)[0];jac=r0*np.sin(th)/(c*c)
   return (1/F if clock else b/(r*r))*jac/np.sqrt(1-F*b*b/(r*r))
  angle,ae=quad(lambda t:integrand(t,False),0,end,epsabs=tol,epsrel=tol,limit=600);time,te=quad(lambda t:integrand(t,True),0,end,epsabs=tol,epsrel=tol,limit=600)
  return {'b':b,'outer_R':outer,'r_turn':r0,'phi_half':angle,'time_half':time,'deflection_finite_angle':2*angle-np.pi,'deflection_subtracted_flat_finite_angle':2*angle-2*np.arccos(b/outer),'time_delay_fixed_b':2*time-2*np.sqrt(outer*outer-b*b),'quadrature_error_angle':2*ae,'quadrature_error_time':2*te}
ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());out={'base_commit':BASE,'physics_target_assertions':0,'box_mesh_checks':[],'core_grazing':[]}
for req in cfg['states']:
 d=json.loads(Path(req['source']).read_text());ref=next(r for r in d['rows'] if r['kappa']==.04 and r['status']==0);main=Geometry(ref);cd=json.loads(Path(req['check_source']).read_text());alt=next(r for r in cd[req['check_collection']] if r['kappa']==.04 and r['status']==0);rows=[('R70_collocation',alt)]
 for fd in alt.get('independent',[]):
  r=dict(alt,r=fd['r'],y_scaled=np.asarray(fd['y_augmented_scaled'])[:13],p=np.asarray(fd['y_augmented_scaled'])[13:,-1],M_ADM=fd['M_ADM']);rows.append(('R70_FD_'+str(fd['N']),r))
 for label,r in rows:
  geom=Geometry(r);entry={'state':ref['state_id'],'method':label,'M_ADM':r['M_ADM'],'M_delta':r['M_ADM']-ref['M_ADM'],'null':[],'orbit':[],'metric':geom.map_and_fit(2e-12)}
  for mult in [3.,20.,70.]:
   b=mult*ref['R_wall'];a=main.null(b,300*b,2e-12);z=geom.null(b,300*b,2e-12);entry['null'].append({'b':b,'reference':a,'alternative':z,'angle_difference':z['deflection_subtracted_flat_finite_angle']-a['deflection_subtracted_flat_finite_angle']})
  for mult in [30.,70.]:
   p=mult*ref['R_wall'];a=main.orbit(p,.3,2e-12);z=geom.orbit(p,.3,2e-12);entry['orbit'].append({'p':p,'reference':a,'alternative':z,'advance_difference':z['advance']-a['advance']})
  out['box_mesh_checks'].append(entry);emit(args.output,out)
 # This changes the comparison preparation: extend vacuum RN through the core
 # while keeping the actually measured M,Q. It does not replace the data.
 for rr in [z for z in d['rows'] if z.get('status')==0 and z['kappa'] in [.015,.04,.08]]:
  num=Geometry(rr);vac=RNReference(rr)
  for mult in [2.,3.,4.,6.,12.]:
   b=mult*rr['R_wall'];one=num.null(b,300*b,2e-12);two=vac.null(b,300*b,2e-12);out['core_grazing'].append({'state':rr['state_id'],'kappa':rr['kappa'],'b_over_wall':mult,'b':b,'numerical_spacetime':one,'RN_extended_reference':two,'angle_departure':one['deflection_subtracted_flat_finite_angle']-two['deflection_subtracted_flat_finite_angle'],'fixed_b_delay_departure':one['time_delay_fixed_b']-two['time_delay_fixed_b']});emit(args.output,out)
print(json.dumps({'convergence_variants':len(out['box_mesh_checks']),'core_grazing_comparisons':len(out['core_grazing'])}),flush=True)
