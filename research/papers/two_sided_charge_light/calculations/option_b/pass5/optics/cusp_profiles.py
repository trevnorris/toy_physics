#!/usr/bin/env python3
"""Three new fixed-grid eigenprofiles, no PDE or earlier result replay."""
import argparse,hashlib,importlib.util,json,sys
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 if a.output.exists():raise SystemExit('Existing output: no implicit replay')
 cfg=json.loads(a.input.read_text());root=(a.input.resolve().parent/cfg['paper_root']).resolve();dep=root/cfg['diagnostic_module'];spec=importlib.util.spec_from_file_location('archived_diagnostic',dep);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
 base=json.loads((root/cfg['cartesian_config']).read_text());g=mod.CartesianGuide(base);F=lambda s:6*s**5-15*s**4+10*s**3
 result={'status':'running','config':cfg,'source_sha256':sha(__file__),'config_sha256':sha(a.input),'input_sha256':{cfg['cartesian_config']:sha(root/cfg['cartesian_config']),cfg['diagnostic_module']:sha(dep)},'fixed_dx':g.dx,'fixed_dw':g.dw,'cases':[]}
 for r in cfg['nominal_ratios']:
  altered=dict(base,omega_ratio=r);cont=mod.Continuum(altered);om,v,diag=g.selected(cont.k0,True);actual=om/g.cont.omega0
  locations={}
  for key,ratio in [('nominal',r),('actual_semidiscrete',actual)]:
   ss=brentq(lambda z:F(z)-(1-ratio*ratio),0,1);wc=base['H0']/2+base['layer_width']*(ss-.5)
   locations[key]={'r':ratio,'f_star':1-ratio*ratio,'s_star':ss,'one_minus_s_star':1-ss,'w_star':wc,'distance_from_bulk_edge_in_cells':base['layer_width']*(1-ss)/g.dw}
  u=v[:g.nw];take=np.flatnonzero((g.w>=base['H0']/2-base['layer_width']/2)&(g.w<=base['H0']/2+base['layer_width']/2));i=take[np.argmax(abs(u[take]))]
  row={'nominal_r':r,'actual_r':actual,'k':cont.k0,'critical_locations':locations,'discrete_positive_interface_peak_w':float(g.w[i]),'peak_node_index':int(i),'interface_peak_over_center':float(abs(u[i])/abs(u[g.nw//2])),'eigenproblem':diag}
  result['cases'].append(row);print(json.dumps(row),flush=True)
  if not np.isfinite(om):raise RuntimeError('Nonfinite frequency; raw diagnostic emitted')
 result['status']='completed';a.output.write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
