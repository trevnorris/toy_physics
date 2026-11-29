"""Standalone guarded entry points. No Git, network, production states or shared paths.
Use --plan to describe commands without launching them. The single-mouth target
defaults to the thirteen-case suite and its summary; --case selects one evolution.
"""
from pathlib import Path
import argparse,datetime,hashlib,json,subprocess,sys
P=Path(__file__).resolve().parent
E=P/'evidence';T=E/'software/stage1_solver/tools';M=E/'research/pde_ledger_v3/_measurements'

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('target',choices=['single-mouth-probe','single-mouth-summary','static-collapse','static-box-bias','figures','algebra-sympy','algebra-wolfram','m1','m2','reserved','ode','wave','ode-summary','wave-summary','rigid-gliding','gliding-controls','virial','rim','energy-sympy','energy-wolfram','rigid-throat','gliding-summary','rim-summary'])
 ap.add_argument('--case');ap.add_argument('--plan',action='store_true');a=ap.parse_args()
 if a.target=='single-mouth-probe' and a.case is None:
  cases=['primary-0','primary-0.3','primary-0.5','primary-0.7','primary-1','box-0','box-0.7','grid-0','grid-0.7','dt-0.7','dt-0.3','dt-0.5','dt-1']
  commands=[[sys.executable,str(P/'reproduce.py'),a.target,'--case',case] for case in cases]
  commands.append([sys.executable,str(P/'reproduce.py'),'single-mouth-summary'])
  if a.plan:
   plans=[json.loads(subprocess.check_output(cmd+['--plan'],cwd=P,text=True)) for cmd in commands]
   print(json.dumps({'commands':plans,'runs':False,'swap':0,'deadlines':None},indent=2))
  else:
   for cmd in commands:subprocess.run(cmd,cwd=P,check=True)
  return
 if a.case is None:a.case='z05_d40'
 manifest=json.loads((P/'SOURCE_MANIFEST.json').read_text())
 for r in manifest['files']:
  if hashlib.sha256((E/r['path']).read_bytes()).hexdigest()!=r['sha256']:raise RuntimeError('Source changed: '+r['path'])
 if (P/'scripts/s11c_guarded_run.py').read_bytes()!=(E/'scripts/s11c_guarded_run.py').read_bytes():raise RuntimeError('Guard differs from baseline')
 stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S%f')
 run=P/'_scratch/reproduction'/(a.target+'-'+stamp)
 log=P/'_scratch/s11c'/(a.target+'-'+stamp)
 extra_inputs={};cfg=None;cap=2;out=run/'result.json';cmd=[]
 def script(name):return [sys.executable,str(T/(name+'.py'))]
 def pathmap(x):
  if isinstance(x,dict):return {k:pathmap(v) for k,v in x.items()}
  if isinstance(x,list):return [pathmap(v) for v in x]
  if isinstance(x,str) and x.startswith(('research/','software/')):
   p=E/x
   if not p.is_file():raise FileNotFoundError('Unbundled input: '+x)
   return str(p)
  return x
 if a.target=='single-mouth-probe':
  cmd=[sys.executable,str(P/'calculations/single_mouth_probe.py'),'--case',a.case]
 elif a.target=='single-mouth-summary':cmd=[sys.executable,str(P/'calculations/single_mouth_summary.py')]
 elif a.target=='static-collapse':cmd=[sys.executable,str(P/'calculations/static_collapse.py')]
 elif a.target=='static-box-bias':cmd=[sys.executable,str(P/'calculations/static_box_bias.py')]
 elif a.target=='figures':cmd=[sys.executable,str(P/'render_figures.py')]
 elif a.target.startswith('algebra-'):
  cmd=([sys.executable,str(P/'calculations/derive_sympy.py')] if a.target.endswith('sympy') else ['math','-script',str(P/'calculations/derive.wl')])
 elif a.target in ('energy-sympy','energy-wolfram'):
  cmd=script('two_drain_energy') if a.target.endswith('sympy') else ['math','-script',str(T/'two_drain_energy.wl')]
 elif a.target in ('rigid-gliding','gliding-controls','virial'):
  name={'rigid-gliding':'gliding_sink_0pn','gliding-controls':'gliding_sink_controls','virial':'virial_sink_0pn'}[a.target]
  cap={'rigid-gliding':8,'gliding-controls':4,'virial':2}[a.target];cmd=script(name)+['--output',str(out)]
 elif a.target=='rigid-throat':
  data=json.loads((M/'mouth_radius_pivot.json').read_text())
  specs={r['name']:r for r in data['cases']}
  if a.case not in specs:raise ValueError('Use --case from '+', '.join(specs))
  spec=specs[a.case];original=spec['worker_command'];cap=spec['memory_bytes']//(1024**3)
  cmd=[sys.executable,str(E/original[1])]+original[2:]
 elif a.target=='gliding-summary':
  data=json.loads((M/'gliding_virial_0pn.json').read_text())
  for key in ('acoustic','virial','controls'):extra_inputs[key+'.json']=data['runs'][key]['measurements']
  cmd=script('gliding_virial_0pn_summary')+['--input']+[str(run/(k+'.json')) for k in ('acoustic','virial','controls')]+['--output',str(run/'summary')]
 elif a.target=='rim-summary':
  data=json.loads((M/'rim_pair_binding_0pn.json').read_text())
  extra_inputs['experiment.json']=data['runs']['experiment']['measurements']
  cmd=script('rim_pair_binding_summary')+['--input',str(run/'experiment.json'),'--output',str(run/'summary')]
 elif a.target in ('m1','m2','reserved','ode','wave','rim'):
  name={'m1':'zero_pn_effective_m1','m2':'zero_pn_effective_m2','reserved':'zero_pn_effective_prepare','ode':'zero_pn_effective_ode','wave':'zero_pn_effective_wave','rim':'rim_pair_binding_0pn'}[a.target]
  inp={'m1':'zero_pn_effective_config.json','m2':'zero_pn_effective_m2_config.json','reserved':'zero_pn_effective_m3_config.json','ode':'zero_pn_effective_ode_live_config.json','wave':'zero_pn_effective_wave_configs/'+a.case+'.json','rim':'rim_pair_binding_0pn_config.json'}[a.target]
  if a.target=='wave':
   cases={p.stem for p in (T/'zero_pn_effective_wave_configs').glob('*.json')}
   if a.case not in cases:raise ValueError('Unknown frozen wave case')
   cap=28 if 'box384' in a.case else 12 if any(v in a.case for v in ('box','grid','causal')) else 6
  cfg=pathmap(json.loads((T/inp).read_text()));cmd=script(name)+['--input',str(run/'input.json'),'--output',str(out)]
  if a.target=='reserved':cmd+=['--mode','evaluate']
 elif a.target=='ode-summary':
  cmd=script('zero_pn_effective_ode_summary')+['--input',str(M/'zero_pn_effective_ode_live.json'),'--output',str(out),'--figure-output',str(run/'original.png')]
 elif a.target=='wave-summary':
  cfg=pathmap(json.loads((T/'zero_pn_effective_wave_summary_config.json').read_text()));cap=28
  cmd=script('zero_pn_effective_wave_summary')+['--input',str(run/'input.json'),'--output',str(out),'--figure-output',str(run/'original.png'),'--causal-figure-output',str(run/'causal.png')]
 guarded=[sys.executable,str(P/'scripts/s11c_guarded_run.py'),'--pool','paper1_gliding_mouth','--memory-gib',str(cap),'--log-directory',str(log),'--']+cmd
 if a.plan:
  print(json.dumps({'command':guarded,'configuration':cfg,'embedded_inputs':list(extra_inputs),'memory_gib':cap,'swap':0,'deadlines':None,'runs':False},indent=2));return
 run.mkdir(parents=True)
 for name,value in extra_inputs.items():(run/name).write_text(json.dumps(value,indent=2)+'\n')
 if cfg is not None:(run/'input.json').write_text(json.dumps(cfg,indent=2)+'\n')
 # All workloads remain guarded; this launcher adds no wall/CPU/inactivity timeout.
 with (run/'launcher.log').open('w') as stream:code=subprocess.call(guarded,cwd=P,stdout=stream,stderr=subprocess.STDOUT)
 receipt={'target':a.target,'command':guarded,'log_directory':str(log.relative_to(P)),'exit_code':code,'configuration_adaptation':'Path relocation only; no physics parameters changed','executed':True}
 (run/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
 print(json.dumps({'target':a.target,'exit_code':code,'receipt':str((run/'receipt.json').relative_to(P))}))
 if code:raise SystemExit(code)
if __name__=='__main__':main()
