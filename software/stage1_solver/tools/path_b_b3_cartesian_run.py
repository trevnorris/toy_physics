#!/usr/bin/env python3
"""Guarded 3D execution and independent local Hamiltonian derivative controls."""
import argparse,json
from pathlib import Path
import numpy as np
from path_b_b3_common import BASE,emit,clean
from path_b_b3_cartesian import Cartesian
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());lat=Cartesian(cfg['lattice']);out={'base_commit':BASE,'config':cfg,'physics_target_assertions':0,'initial_gauss':lat.initial_gauss,'rows':[lat.measure(0.)]};emit(args.output,out);print(json.dumps({'initial_gauss':lat.initial_gauss,'initial_observables':clean(out['rows'][0])}),flush=True)
 if lat.initial_gauss['info'] or not np.isfinite(out['rows'][0]['H']):raise RuntimeError('Initial numerical validity failure; raw retained')
 if cfg.get('mode')=='hamiltonian_verification':
  verify_time=cfg.get('verify_time',0.);lat.set_weights(verify_time)
  rng=np.random.default_rng(cfg['random_seed']);lat.u+=rng.normal(0,.003,lat.u.shape);lat.pu+=rng.normal(0,.001,lat.u.shape);lat.psi+=rng.normal(0,.003,lat.psi.shape)+1j*rng.normal(0,.003,lat.psi.shape);lat.p+=rng.normal(0,.001,lat.p.shape)+1j*rng.normal(0,.001,lat.p.shape)
  for x in lat.theta:x+=rng.normal(0,.003,x.shape)
  # A random algebraic fixture need not satisfy Gauss; the exact change of the
  # constraint is tested independently of its nonzero initial value.
  before=lat.div()-(lat.charges()[0]-lat.charges()[1]);Q0=np.sum(lat.charges(),axis=(1,2,3));eps=cfg['difference_step'];index=(lat.n//2,)*3;results=[]
  specifications=[('u',lat.u,index,1.,'pu',-1.),('psi_real',lat.psi,(0,)+index,1.,'p_real',-.5),('psi_imag',lat.psi,(0,)+index,1j,'p_imag',-.5),('theta_x',lat.theta[0],index,1.,'e_x',-1.),('pu',lat.pu,index,1.,'u',1.),('p_real',lat.p,(0,)+index,1.,'psi_real',.5),('p_imag',lat.p,(0,)+index,1j,'psi_imag',.5),('e_x',lat.e[0],index,1.,'theta_x',1.)]
  def scalar(name):
   if name in ['u','pu']:return float(getattr(lat,name)[index])
   if name in ['theta_x','e_x']:return float((lat.theta if name=='theta_x' else lat.e)[0][index])
   arr=lat.psi if name.startswith('psi') else lat.p;v=arr[(0,)+index];return float(v.real if name.endswith('real') else v.imag)
  for name,array,ind,direction,response,factor in specifications:
   old=array[ind];array[ind]=old+eps*direction;plus=lat.measure(verify_time)['H'];array[ind]=old-eps*direction;minus=lat.measure(verify_time)['H'];array[ind]=old
   results.append({'variable':name,'response':response,'H_plus':plus,'H_minus':minus,'finite_difference_H':(plus-minus)/(2*eps),'predicted_canonical_rate':factor*(plus-minus)/(2*eps),'response_before':scalar(response)})
   out['verification_pending']={'derivative_comparisons':results};emit(args.output,out)
  dt=cfg['subflow_step'];lat.step(verify_time,dt)
  for row in results:row['measured_split_rate']=(scalar(row['response'])-row['response_before'])/dt;row['rate_discrepancy']=row['measured_split_rate']-row['predicted_canonical_rate']
  after=lat.div()-(lat.charges()[0]-lat.charges()[1]);out['verification']={'fixture':'random Hamiltonian fixture; not a physical stability preparation','derivative_comparisons':results,'Gauss_change_max':float(np.max(abs(after-before))),'species_charge_changes':np.sum(lat.charges(),axis=(1,2,3))-Q0};emit(args.output,out);print(json.dumps(clean(out['verification'])),flush=True)
  if any(not np.isfinite(x['rate_discrepancy']) or abs(x['rate_discrepancy'])>cfg['derivative_tolerance'] for x in results):raise RuntimeError('Hamiltonian derivative mismatch; raw quantities retained')
  return
 initial=Path(args.output).with_suffix('.initial.npz');lat.save(initial);out['initial_fields']=str(initial);emit(args.output,out)
 dt=cfg['dt'];steps=int(round(cfg['T']/dt));sample=max(1,int(round(cfg['sample_dt']/dt)))
 for j in range(steps):
  lat.step(j*dt,dt)
  if (j+1)%sample==0 or j==steps-1:
   row=lat.measure((j+1)*dt);out['rows'].append(row);emit(args.output,out)
   if not np.isfinite(row['H']):raise RuntimeError('Nonfinite PDE state; raw sample retained')
 final=Path(args.output).with_suffix('.final.npz');lat.save(final);out['final_fields']=str(final)
 rows=out['rows'];H0=rows[0]['H'];t=np.array([x['t'] for x in rows]);power=np.array([x['power_metric'] for x in rows]);work=np.r_[0,np.cumsum((power[1:]+power[:-1])*np.diff(t)/2)];H=np.array([x['H'] for x in rows]);out['work_integral_sample_trapezoid']=work
 out['summary']={'max_H_relative_drift':float(np.max(abs(H/H0-1))),'max_work_balance_relative_residual':float(np.max(abs(H-H0-work))/abs(H0)),'max_Gauss_density':max(x['Gauss_density_max'] for x in rows),'max_Qp_relative_drift':max(abs(x['Qp']/rows[0]['Qp']-1) for x in rows) if rows[0]['Qp'] else None,'max_Qm_relative_drift':max(abs(x['Qm']/rows[0]['Qm']-1) for x in rows) if rows[0]['Qm'] else None,'max_Qm_absolute_drift':max(abs(x['Qm']-rows[0]['Qm']) for x in rows)}
 emit(args.output,out);print(json.dumps(clean(out['summary'])),flush=True)
if __name__=='__main__':main()
