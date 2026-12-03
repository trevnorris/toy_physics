#!/usr/bin/env python3
"""New fixed-charge continuation from committed B2 BVP states; never replay."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_bvp
from path_b_b2_curved import Problem,independent_trapezoid
from path_b_b3_common import BASE,state,saved_gravity,RadialSeed,emit,clean
def solve(prob,seed,tol):
 r=np.linspace(0,prob.R,1201)
 return solve_bvp(lambda r,y,p:prob.rhs(r,y,p),lambda l,z,p:prob.bc(l,z,p),r,seed.sol(r),p=seed.p,S=prob.S,tol=tol,max_nodes=30000)
def raw_solution(prob,sol,request,seed_info):
 F=prob.densities(sol.x,sol.y,sol.p)[0]
 return {'request':request,'seed':seed_info,'state_id':prob.row['state_id'],'kappa':prob.k,'R':prob.R,'status':int(sol.status),'message':sol.message,
  'r':sol.x,'y_scaled':sol.y,'p':sol.p,'integral_scales':{'energy':prob.es,'charge':prob.qs},'minimum_F_raw':float(np.min(F)),
  'rms_residuals_raw':sol.rms_residuals,'max_boundary_residual_raw':float(np.max(abs(prob.bc(sol.y[:,0],sol.y[:,-1],sol.p))))}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());name=cfg['state'];row=state(name);old=[x for x in saved_gravity() if x['state_id']==name];out={'base_commit':BASE,'state':name,'physics_target_assertions':0,'reused_B2_states':[{'kappa':x['kappa'],'M_ADM':x['M_ADM'],'source':x['immutable_source']} for x in old],'rows':[],'checks':[]}
 byk={x['kappa']:x for x in old};last=None
 for k in cfg['couplings']:
  if k in byk:raise RuntimeError('completed B2 coupling is input only; no replay')
  prior=max([x for x in list(byk.values()) if x['kappa']<k],key=lambda x:x['kappa']);seed=RadialSeed(prior);prob=Problem(row,kappa=k,R=cfg['R']);request={'kappa':k,'R':cfg['R'],'tol':cfg['tol']};sol=solve(prob,seed,cfg['tol']);result=raw_solution(prob,sol,request,prior.get('immutable_source',{'new_continuation_kappa':prior['kappa']}));out['rows'].append(result);emit(args.output,out)
  print(json.dumps(clean({z:result[z] for z in ['state_id','kappa','R','status','minimum_F_raw','max_boundary_residual_raw']})),flush=True)
  if sol.status or not np.all(np.isfinite(sol.y)) or result['minimum_F_raw']<=0:
   out['continuation_stop']='Numerical continuation stopped at first unsuccessful/invalid state. This does not establish physical nonexistence or identify a turning point.';emit(args.output,out);break
  result.update(prob.measure(sol));byk[k]=result;last=(prob,sol);emit(args.output,out)
  print(json.dumps({z:result[z] for z in ['kappa','M_ADM','ADM_over_Eflat','minimum_F','center_lapse','wp','R_wall','Komar_over_ADM']}),flush=True)
 # Independent boxes and finite-difference discretization only at new couplings.
 for check in cfg.get('checks',[]):
  k=check['kappa']
  if k not in byk or 'immutable_source' in byk[k]:continue
  seed=RadialSeed(byk[k]);prob=Problem(row,kappa=k,R=check['R']);sol=solve(prob,seed,check['tol']);result=raw_solution(prob,sol,check,{'new_continuation_kappa':k});out['checks'].append(result);emit(args.output,out)
  if sol.status or not np.all(np.isfinite(sol.y)) or result['minimum_F_raw']<=0:
   result['validity']='Independent box/mesh solve unsuccessful; raw result retained.';emit(args.output,out);break
  result.update(prob.measure(sol));emit(args.output,out)
  for N in check.get('independent_N',[]):
   fd=independent_trapezoid(prob,sol,N);result.setdefault('independent',[]).append(fd);emit(args.output,out)
   print(json.dumps(clean({z:fd[z] for z in ['N','newton_residual','max_field_discrepancy','M_ADM','M_Komar']})),flush=True)
   if not np.isfinite(fd['newton_residual']) or fd['newton_residual']>1e-7:
    out['independent_stop']='Finite-difference validity check failed; raw retained; no retry.';emit(args.output,out);return
 emit(args.output,out)
if __name__=='__main__':main()
