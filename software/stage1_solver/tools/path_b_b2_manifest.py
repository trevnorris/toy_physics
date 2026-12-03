#!/usr/bin/env python3
"""Mechanical B2 archival, byte hashing and guard-receipt collection only.

No CAS/numerical computation or model evaluation. Never reads preregistration.
Run after all guarded jobs have ended; the generator is not a science workload.
"""
import argparse,gzip,hashlib,json,platform,shlex,shutil,subprocess,sys
from datetime import datetime,timezone
from importlib.metadata import version
from pathlib import Path

BASE='645cfd8639bcbb47b545465717b967dee47261d7'
FORBIDDEN='docs/notes/path_b_defect_preregistration_2026-12-02.md'
def digest(path):
 path=Path(path)
 if str(path)==FORBIDDEN:raise ValueError('preregistration excluded from reads')
 h=hashlib.sha256()
 with path.open('rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 return {'path':str(path),'bytes':path.stat().st_size,'sha256':h.hexdigest()}
def read(path):return json.loads(Path(path).read_text())
def git(*args):return subprocess.check_output(['git',*args],text=True).strip()
def references(x):
 if isinstance(x,dict):
  if isinstance(x.get('path'),str) and isinstance(x.get('sha256'),str):yield x
  for v in x.values():yield from references(v)
 elif isinstance(x,list):
  for v in x:yield from references(v)
def utc(path):return datetime.fromtimestamp(Path(path).stat().st_mtime,timezone.utc).isoformat()

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=read(args.input)
 root=Path(cfg['root']);destination=Path(cfg['data']);destination.mkdir(parents=True,exist_ok=True)
 b1path=Path('research/pde_ledger_v3/_measurements/path_b_stage1_b1.json');b1=read(b1path)
 refs=list(references(b1));mismatch=[]
 for entry in refs:
  p=Path(entry['path'])
  if not p.exists() or digest(p)['sha256']!=entry['sha256']:mismatch.append(entry['path'])
 preservation={'base_commit':BASE,'HEAD':git('rev-parse','HEAD'),'B1_hash_entries_checked':len(refs),'B1_hash_mismatches':mismatch,
  'B1_manifest':digest(b1path),'B1_review':digest('software/stage1_solver/reports/path_b_stage1_b1_opus_review.md'),
  'B1_review_literal_verdict':'SCOPED CLEAR','B1_checkpoint_subject':git('show','-s','--format=%s','HEAD'),
  'B1_checkpoint_signature_status':git('show','-s','--format=%G?','HEAD'),
  'tracked_worktree_diff_names':git('diff','--name-only',BASE),
  'staged_names':git('diff','--cached','--name-only'),
  'locked_commits':{r:git('rev-parse',r) for r in ['356445e1','ba1431e7','54b09766','b1f8de4b','185ad1a7']},
  'name_status_locked_Paper4_to_base':git('diff','--name-status','b1f8de4b',BASE),
  'preregistration_contents_read':False,'push_performed':False,'B2_committed':False}
 preservation['pre_checkpoint_B1_hash_check']=read(root/'b1_hash_check.json')
 # Emit preservation evidence before mechanical guards.
 (root/'packaging_preservation.json').write_text(json.dumps(preservation,indent=2)+'\n')
 if mismatch or len(refs)!=880:raise RuntimeError('B1 artifact preservation mismatch')
 if preservation['HEAD']!=BASE or preservation['tracked_worktree_diff_names'] or preservation['staged_names']:
  raise RuntimeError('base/index/tracked-tree preservation mismatch')
 analysis_cfg=read('software/stage1_solver/tools/path_b_b2_analysis_config.json')
 names=['foundations','boost','uniform','uniform_ray','gravity_primary','gravity_secondary','gravity_checks','gravity_mild','gravity_mild_checks',
  'firstlaw','firstlaw_limits','saved_checks','variation','variation_complete','analysis','diagnostics','evidence']+analysis_cfg['pde_jobs']
 archives=[];rawmap={}
 fields=read(root/'field_archives.json') if (root/'field_archives.json').exists() else None
 if fields is None:raise RuntimeError('field archival has not completed')
 fieldmap={x['source']['path']:x for x in fields['archives']}
 for name in names:
  source=root/(name+'.json');target=destination/(name+'.json.gz');target.write_bytes(gzip.compress(source.read_bytes(),mtime=0))
  raw=digest(source);archive=digest(target);rawmap[str(source)]=archive
  archives.append({'source':raw,'archive':archive,'compression':'gzip, mtime=0; decompression exactly recovers source bytes'})
  if name.startswith('pde_'):
   data=read(source)
   for key in ['initial_fields','final_fields']:
    src=Path(data[key]);record=fieldmap[str(src)];rawmap[str(src)]=record['archive'];archives.append(record)
    # Remove only our earlier duplicate copies of ignored snapshots. The original
    # local NPZ remains, and the numeric JSON has verified every array byte.
    duplicate=destination/src.name
    if duplicate.exists():
     if digest(duplicate)['sha256']!=record['source']['sha256']:raise RuntimeError('changed local duplicate; refuse removal')
     duplicate.unlink()
 # All B1 archive inputs used by calculations or archived-neighbor diagnostics.
 b1names=['seed','charged_up','charged_core','partial','secondary_down','secondary_charged_up',
  'neutral_up','neutral_down','secondary_up','secondary_charged_core']
 b1inputs=[digest(Path('research/pde_ledger_v3/_measurements/path_b_stage1_b1_data')/(n+'.json.gz')) for n in b1names]
 choice={'neutral':'seed','charged':'charged_up','high_em':'charged_core','partial':'partial',
  'secondary_neutral':'secondary_down','secondary_charged':'secondary_charged_up'}
 b1lookup={Path(x['path']).name.split('.')[0]:x for x in b1inputs}
 toolsdir=Path('software/stage1_solver/tools');common=toolsdir/'path_b_b2_common.py';curved=toolsdir/'path_b_b2_curved.py'
 history=[]
 for folder in sorted(Path('_scratch/s11c').glob('path_b_b2_*')):
  invpath=folder/'invocation.json';name=folder.name
  if not invpath.exists():
   # The two actual tool-returned launcher refusals preceded invocation.json.
   if name not in ['path_b_b2_gravity_mild_checks','path_b_b2_firstlaw_limits']:
    raise RuntimeError('unrecognized incomplete run directory '+str(folder))
   short=name.removeprefix('path_b_b2_');cmd=['python3','scripts/s11c_guarded_run.py','--pool','path-b-b2','--memory-gib','2','--log-directory',str(folder),'--',
    'python3',str(curved),'--input',str(toolsdir/('path_b_b2_'+short+'_config.json')),'--output',str(root/(short+'.json'))]
   history.append({'name':name,'argv':cmd,'command':shlex.join(cmd),'workload_started':False,'exit_code':1,
    'launcher_error':'RuntimeError: aggregate worker budget exhausted','error_provenance':'literal tool-returned exception; admission exited before creating invocation or resource receipts',
    'attempt_directory_mtime_utc':utc(folder),'memory_cap_bytes':2147483648,'swap_cap_bytes':0,
    'peak_sampled_bytes':None,'kernel_hwm_bytes':None,'process_hwm_bytes':None,
    'wall_deadline_seconds':None,'cpu_deadline_seconds':None,'inactivity_deadline_seconds':None});continue
  inv=read(invpath);outcome=read(folder/'outcome.json');work=inv['command'];src=Path(work[1]);cfgpath=Path(work[work.index('--input')+1]);output=Path(work[work.index('--output')+1]);rcfg=read(cfgpath)
  executed=toolsdir/'path_b_b2_versions/variation_initial.py' if name=='path_b_b2_variation' else src
  local=[executed];inputs=[digest(cfgpath)]
  kind=src.stem.removeprefix('path_b_b2_')
  if kind in ['boost','curved','uniform','axisym','saved_checks','analysis','diagnostics','reports','field_archive']:local.append(common)
  if kind in ['uniform','saved_checks']:local.append(curved)
  selected=[]
  if kind=='curved':selected=sorted(set(x['state'] for x in rcfg['requests']))
  elif kind=='axisym':selected=[rcfg['state']]
  elif kind=='uniform':selected=rcfg['states']
  elif kind=='boost':selected=list(choice)
  elif kind=='saved_checks':selected=sorted(set(x['state'] for x in rcfg['requests']));inputs.append(digest(rcfg['source']))
  inputs.extend([b1lookup[choice[n]] for n in selected])
  if kind=='analysis':
   inputs.extend(b1inputs)
   inputnames=['boost','uniform','gravity_primary','gravity_secondary','gravity_mild','gravity_checks','gravity_mild_checks','saved_checks','firstlaw','firstlaw_limits','uniform_ray']+rcfg['pde_jobs']
   for n in inputnames:
    p=root/(n+'.json');inputs.append(digest(p))
    if n.startswith('pde_'):
     dd=read(p);inputs.extend(digest(dd[k]) for k in ['initial_fields','final_fields'])
  elif kind=='diagnostics':inputs.extend([digest(rcfg['analysis']),digest(rcfg['figure'])])
  elif kind=='reports':
   inputs.extend([digest(root/(n+'.json')) for n in ['analysis','diagnostics','boost','uniform']]);inputs.append(digest(rcfg['template']))
  elif kind=='evidence':inputs.extend([digest(root/(n+'.json')) for n in rcfg['objects']])
  elif kind=='field_archive':
   inputs.append(digest(rcfg['analysis_config']))
   for n in analysis_cfg['pde_jobs']:
    p=root/(n+'.json');dd=read(p);inputs.append(digest(p));inputs.extend(digest(dd[k]) for k in ['initial_fields','final_fields'])
  samples=[json.loads(line) for line in (folder/'resource-samples.jsonl').read_text().splitlines() if line]
  raw=read(output) if output.exists() else {}
  receipts={p.name:{'file':digest(p),'contents':read(p)} for p in folder.glob('*.json')}
  receipts['resource-samples.jsonl']={'file':digest(folder/'resource-samples.jsonl'),'contents':samples}
  command=['python3','scripts/s11c_guarded_run.py','--pool','path-b-b2','--memory-gib','2','--log-directory',str(folder),'--']+work
  outputmeta=digest(output) if output.exists() else None
  if outputmeta and str(output) in rawmap:outputmeta['durable_archive']=rawmap[str(output)]
  record={'name':name,'argv':command,'command':shlex.join(command),'workload_command':work,'workload_started':True,
   'source_path_at_execution':str(src),'executed_source_snapshot':digest(executed),'local_code_dependencies':[digest(x) for x in local],
   'inputs':inputs,'started_utc':inv['startedUtc'],'finished_receipt_mtime_utc':utc(folder/'outcome.json'),
   'exit_code':outcome['exitCode'],'outcome':outcome,'memory_cap_bytes':inv['memoryMax'],'swap_cap_bytes':inv['swapMax'],
   'peak_sampled_bytes':max(int(x['memory.current']) for x in samples),'kernel_hwm_bytes':max(int(x['memory.peak']) for x in samples),
   'process_hwm_bytes':raw.get('process_hwm_bytes'),'maximum_sampled_swap_bytes':max(int(x['memory.swap.current']) for x in samples),
   'process_hwm_scope':'Last raw output emission; a failed run can exit after it. kernel_hwm_bytes is the cgroup peak across the full guarded workload.',
   'wall_deadline_seconds':inv['wallDeadlineSeconds'],'cpu_deadline_seconds':None,'inactivity_deadline_seconds':inv['inactivityDeadlineSeconds'],
   'guard_receipts':receipts,'stdout':digest(folder/'stdout'),'stderr':digest(folder/'stderr'),
   'stderr_verbatim':(folder/'stderr').read_text(),'output':outputmeta,
   # Every printed scientific summary is a literal quoted line; full field arrays
   # live in the raw archives instead of being mistaken for a transcript.
   'quoted_stdout_lines':(folder/'stdout').read_text().splitlines()}
  history.append(record)
 history.sort(key=lambda r:r.get('started_utc',r.get('attempt_directory_mtime_utc','')))
 files=[]
 for p in toolsdir.glob('path_b_b2_*'):
  if p.is_file():files.append(p)
  elif p.is_dir():files.extend(x for x in p.rglob('*') if x.is_file() and '__pycache__' not in x.parts)
 files.extend(destination.iterdir());files.extend(Path(x) for x in cfg['reports_and_figure'])
 artifacts=[digest(p) for p in sorted(set(files))]
 result={'schema':'path_b_stage2_b2_manifest_v1','base_commit':BASE,
  'status':'packaged_uncommitted_author_calculations_review_pending',
  'review_status':'STOP for orchestrator audit and fresh independent Claude Opus review; no B2 clearance claimed',
  'scientific_limitations':['Infinite-domain charged global-CoE/PDE equivalence precision remains unresolved; finite-box bias is measured, retained and separated from explicit paired controls.',
   'One optional secondary-neutral kappa=0.03 R=70 cold-start BVP failed and was excluded; no physical nonexistence claim.',
   'Fixed-composition concavity is not an exhaustive two-charge fission survey; G_ind is supplied, not derived.'],
  'preservation':preservation,'immutable_B1_input_bundle':b1inputs,
  'software_environment':{'python':sys.version,'platform':platform.platform(),'packages':{n:version(n) for n in ['numpy','scipy','sympy','matplotlib']},
   'guard_source':digest('scripts/s11c_guarded_run.py')},
  'run_history':history,'raw_output_archives':archives,'artifacts':artifacts,
  'scientific_summary':read(root/'diagnostics.json'),'figure_visually_inspected':True,
  'artifact_hash_validation':{'checked':len(artifacts),'mismatches':[x['path'] for x in artifacts if digest(x['path'])['sha256']!=x['sha256']]},
  'manifest_self_hash':'Not embedded, to avoid a circular digest. All other durable package files are hashed.',
  'metadata_command':shlex.join(['python3',__file__,'--input',args.input,'--output',args.output]),
  'metadata_scope':'Archival, byte hashing, stored guard receipts, git name/status/object queries only; no scientific calculation outside guarded jobs.'}
 Path(args.output).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
 print(json.dumps({'base_commit':BASE,'B1_hash_entries':len(refs),'B1_mismatches':mismatch,'artifact_count':len(artifacts),'run_history_count':len(history),
  'workload_nonzero_exits':[r['name'] for r in history if r['workload_started'] and r['exit_code']],
  'admission_refusals':[r['name'] for r in history if not r['workload_started']],
  'max_peak_sampled_bytes':max(r['peak_sampled_bytes'] or 0 for r in history),'max_kernel_hwm_bytes':max(r['kernel_hwm_bytes'] or 0 for r in history),
  'manifest':digest(args.output)}),flush=True)
if __name__=='__main__':main()
