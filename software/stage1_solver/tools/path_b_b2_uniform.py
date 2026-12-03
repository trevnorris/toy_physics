#!/usr/bin/env python3
"""Independent lapse/spatial probes, solved at fixed conserved charges."""
import argparse,json
from pathlib import Path
import numpy as np
from path_b_b2_curved import Problem
from path_b_b2_common import BASE,state,emit,encode
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args()
 cfg=json.loads(Path(args.input).read_text());out={'base_commit':BASE,'rows':[],'physics_target_assertions':0}
 for name in cfg['states']:
  row=state(name)
  for path in ['GR_like','lapse_only','space_only']:
   for U in cfg['U']:
    A=np.exp(-U) if path!='space_only' else 1.;B=np.exp(U) if path!='lapse_only' else 1.
    prob=Problem(row,mode='uniform',A=A,B=B,R=50.);sol=prob.solve();result=prob.measure(sol)
    result.update({'path':path,'U':U,'source':row['source']});out['rows'].append(result);emit(args.output,out)
    print(json.dumps({k:v for k,v in result.items() if k not in ('r','y_scaled')},default=encode),flush=True)
    if sol.status:raise RuntimeError('uniform BVP convergence failure; raw preserved')
  # Deliberately fixed coordinate frequencies changes the state preparation.
  # It is an ablation of the fixed-charge protocol, not a new term in the action.
  prob=Problem(row,mode='uniform',A=np.exp(-.01),B=np.exp(.01),R=50.,fixed_frequency=True)
  sol=prob.solve();result=prob.measure(sol);result.update({'path':'fixed_coordinate_frequency_ablation','U':.01})
  out['rows'].append(result);emit(args.output,out)
  print(json.dumps({k:v for k,v in result.items() if k not in ('r','y_scaled')},default=encode),flush=True)
  if sol.status:raise RuntimeError('ablation BVP convergence failure; raw preserved')
if __name__=='__main__':main()
