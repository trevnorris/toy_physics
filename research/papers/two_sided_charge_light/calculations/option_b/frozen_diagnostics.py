#!/usr/bin/env python3
"""Additional selections/reductions of frozen diagnostics; no evolution."""
import argparse,hashlib,json,math
from pathlib import Path

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 cfg=json.loads(a.input.read_text());root=(a.input.parent/cfg['paper_root']).resolve();rows=[];inputs={}
 def read(n):
  f=root/n;inputs[n]=hashlib.sha256(f.read_bytes()).hexdigest();return json.loads(f.read_text())
 s=read(cfg['summary']);turn=read(cfg['turnon']);stage=read(cfg['stage1'])
 for i,r in enumerate(s['rows']):
  if r.get('test')=='lattice_summary' and r['name']=='monopole':
   rows.append({'test':'null_split','protocol':r['protocol'],'source':cfg['summary'],'selector':'/rows/'+str(i),**{k:r[k] for k in ['post_E_longitudinal_zero','post_E_corner_zero','post_E_harmonic_zero','post_E_zero','max_energy_work_error','max_continuity']}})
 for tmax in cfg['turnon_windows']:
  samples=[]
  for i,r in enumerate(turn['rows']):
   if r.get('test')=='sample' and 0<=r['t']<=tmax:
    for body in [0,1]:
     numerator=r['magnetic_force_by_source'][body][1-body][0];denominator=r['finite_box_Darwin_magnetic'][body][0]
     samples.append({'t':r['t'],'body':body+1,'numerator':numerator,'denominator':denominator,'absolute_ratio':abs(numerator/denominator),'source_selector':'/rows/'+str(i)})
  peak=max(samples,key=lambda x:x['absolute_ratio'])
  rows.append({'test':'turnon_floor','tmax':tmax,'maximum_absolute_ratio':peak['absolute_ratio'],'peak_t':peak['t'],'peak_body':peak['body'],'samples':samples,'source':cfg['turnon'],'definition':'max over both bodies and integer-time samples, partner x magnetic force / instantaneous finite-box Darwin x force'})
 rows.append({'test':'attachment_budget','maximum_energy_work_error':max(r['max_energy_work_error'] for r in stage['lattice_summaries']),'source':cfg['stage1'],'selection':'maximum over all lattice_summaries; distinct from resolved projected null energy'})
 result={'scope':'Author-written frozen-data reduction for major revision; no new physical evolution or independent review','config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'config_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),'inputs_sha256':inputs,'rows':rows}
 a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
 for r in rows:
  for key,value in r.items():
   if isinstance(value,float) and not math.isfinite(value):raise ValueError('nonfinite diagnostic after raw emission: '+key)
if __name__=='__main__':main()
