#!/usr/bin/env python3
"""Previously unexecuted independent boxes for completed B3 continuation states."""
import argparse,json
from pathlib import Path
import numpy as np
from path_b_b3_gravity import solve,raw_solution
from path_b_b2_curved import Problem,independent_trapezoid
from path_b_b3_common import BASE,state,RadialSeed,emit,clean
ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());old=json.loads(Path(cfg['source']).read_text());out={'base_commit':BASE,'config':cfg,'rows':[],'physics_target_assertions':0}
for request in cfg['requests']:
 row=next(r for r in old['rows'] if r['kappa']==request['kappa'] and r['status']==0);prob=Problem(state(old['state']),kappa=row['kappa'],R=request['R']);sol=solve(prob,RadialSeed(row),request['tol']);r=raw_solution(prob,sol,request,{'new_B3_source':cfg['source']});out['rows'].append(r);emit(args.output,out)
 if sol.status or not np.all(np.isfinite(sol.y)):raise RuntimeError('new box validity failed; raw retained')
 r.update(prob.measure(sol));emit(args.output,out)
 for N in request.get('independent_N',[]):
  x=independent_trapezoid(prob,sol,N);r.setdefault('independent',[]).append(x);emit(args.output,out)
  if not np.isfinite(x['newton_residual']) or x['newton_residual']>1e-7:raise RuntimeError('independent finite difference validity failed; raw retained')
 print(json.dumps(clean({k:r[k] for k in ['state_id','kappa','R','M_ADM','Komar_over_ADM','max_collocation_residual']})),flush=True)
