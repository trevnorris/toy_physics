#!/usr/bin/env python3
"""Independent discretization initialized from a saved B2 result, no BVP replay."""
import argparse,json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from path_b_b2_curved import Problem,independent_trapezoid
from path_b_b2_common import BASE,state,emit,encode
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args()
 cfg=json.loads(Path(args.input).read_text());data=json.loads(Path(cfg['source']).read_text());out={'base_commit':BASE,'rows':[],'physics_target_assertions':0}
 for request in cfg['requests']:
  row=next(x for x in data['rows'] if x['state_id']==request['state'] and x['kappa']==request['kappa'])
  prob=Problem(state(request['state']),mode='gravity',kappa=row['kappa'],R=row['R'])
  r=np.array(row['r']);y=np.array(row['y_scaled']);p=np.array(row['p'])
  interp=CubicHermiteSpline(r,y.T,prob.rhs(r,y,p,singular=True).T)
  sol=SimpleNamespace(sol=lambda z:interp(z).T,p=p)
  for N in request['N']:
   raw=independent_trapezoid(prob,sol,N);raw.update({'state_id':request['state'],'kappa':request['kappa'],'source':cfg['source']})
   out['rows'].append(raw);emit(args.output,out)
   print(json.dumps({k:v for k,v in raw.items() if k not in ('r','y_augmented_scaled')},default=encode),flush=True)
   if not np.isfinite(raw['newton_residual']) or raw['newton_residual']>1e-7:raise RuntimeError('independent numerical failure; raw saved')
if __name__=='__main__':main()
