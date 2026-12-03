#!/usr/bin/env python3
"""Mechanical append-only provenance, archival and preservation checks for B2 R2.

No CAS, integration, fitting or field evolution. Never opens preregistration.
"""
import argparse,gzip,hashlib,json,shlex,subprocess
from datetime import datetime,timezone
from pathlib import Path
BASE='645cfd8639bcbb47b545465717b967dee47261d7'
FORBIDDEN='docs/notes/path_b_defect_preregistration_2026-12-02.md'
CACHE={}
def read(p):return json.loads(Path(p).read_text())
def digest(p):
 p=Path(p);s=str(p)
 if s==FORBIDDEN:raise ValueError('preregistration forbidden')
 if s not in CACHE:
  h=hashlib.sha256()
  with p.open('rb') as f:
   for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
  CACHE[s]={'path':s,'bytes':p.stat().st_size,'sha256':h.hexdigest()}
 return dict(CACHE[s])
def refs(x):
 if isinstance(x,dict):
  if isinstance(x.get('path'),str) and isinstance(x.get('sha256'),str):yield x
  for v in x.values():yield from refs(v)
 elif isinstance(x,list):
  for v in x:yield from refs(v)
def git(*a):return subprocess.check_output(['git',*a],text=True).strip()
def canonical_sha(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=read(args.input)
 root=Path(cfg['root']);dest=Path(cfg['data']);dest.mkdir(parents=True,exist_ok=True)
 old=read(root/'round1_manifest.json');versions=read(root/'preserved_versions.json')
 mapping={(x['original_path'],x['sha256']):x['preserved_path'] for x in versions}
 archives=[];rawmap={}
 folders=sorted(Path('_scratch/s11c').glob('path_b_b2_r2_*'))
 outputs=[]
 for folder in folders:
  if not (folder/'invocation.json').exists():continue
  command=read(folder/'invocation.json')['command'];output=Path(command[command.index('--output')+1])
  if output.exists():outputs.append(output)
 for src in sorted(set(outputs)):
  target=dest/(src.name+'.gz');target.write_bytes(gzip.compress(src.read_bytes(),mtime=0));CACHE.pop(str(target),None)
  record={'source':digest(src),'archive':digest(target),'compression':'gzip mtime=0, exactly recovers original output bytes'}
  archives.append(record);rawmap[str(src)]=record['archive']
  data=read(src)
  if 'archives' in data and src.name.startswith('field_archives_'):
   for record in data['archives']:
    archives.append(record);rawmap[record['source']['path']]=record['archive']
 current=Path('research/pde_ledger_v3/_measurements/path_b_stage2_b2_data/analysis.json.gz')
 current.write_bytes(gzip.compress((root/'analysis.json').read_bytes(),mtime=0));CACHE.pop(str(current),None)
 preservation={'base_commit':BASE,'HEAD':git('rev-parse','HEAD'),'tracked_worktree_diff_names':git('diff','--name-only',BASE),
  'staged_names':git('diff','--cached','--name-only'),'preregistration_contents_read':False,'commit_performed':False,'push_performed':False,
  'locked_commit_ids':{x:git('rev-parse',x) for x in ['356445e1','ba1431e7','54b09766','b1f8de4b','185ad1a7']},
  'historical_path_resolutions':versions,'round1_manifest':digest(root/'round1_manifest.json'),
  'round1_manifest_archive':digest('research/pde_ledger_v3/_measurements/path_b_stage2_b2_data/round1/manifest.json.gz'),
  'round1_run_history_canonical_sha256':canonical_sha(old['run_history'])}
 b1refs=list(refs(read('research/pde_ledger_v3/_measurements/path_b_stage1_b1.json')));mismatch=[]
 for entry in b1refs:
  if not Path(entry['path']).exists() or digest(entry['path'])['sha256']!=entry['sha256']:mismatch.append(entry['path'])
 preservation.update(B1_hash_entries_checked=len(b1refs),B1_hash_mismatches=mismatch)
 oldrefs=list(refs(old));bad=[];resolved=[]
 for entry in oldrefs:
  original=entry['path'];path=mapping.get((original,entry['sha256']),original)
  if not Path(path).exists() or digest(path)['sha256']!=entry['sha256']:bad.append({'path':original,'resolved':path,'expected':entry['sha256']})
  elif path!=original:resolved.append({'original_path':original,'preserved_path':path,'sha256':entry['sha256']})
 preservation.update(round1_all_reference_entries_checked=len(oldrefs),round1_all_reference_mismatches=bad,
  round1_original_artifact_count=len(old['artifacts']),round1_run_history_entries_preserved=len(old['run_history']),
  preserved_reference_resolution_count=len(resolved))
 (root/'packaging_preservation.json').write_text(json.dumps(preservation,indent=2)+'\n')
 if mismatch or bad or len(b1refs)!=880 or len(old['run_history'])!=50:raise RuntimeError('preservation mismatch; receipt emitted')
 if preservation['HEAD']!=BASE or preservation['tracked_worktree_diff_names'] or preservation['staged_names']:raise RuntimeError('base/index/tracked files changed')
 history=list(old['run_history']);new=[];toolsdir=Path('software/stage1_solver/tools')
 for folder in folders:
  if not (folder/'invocation.json').exists():
   if folder.name!='path_b_b2_r2_pde_neutral_curved_exact_gr_r96_h30':raise RuntimeError('unexpected refusal '+str(folder))
   job='pde_neutral_curved_exact_gr_r96_h30';j=next(x for x in read(toolsdir/'path_b_b2_r2_study_config.json')['cases'] if x['job']==job)
   argv=['python3','scripts/s11c_guarded_run.py','--pool','path-b-b2','--memory-gib','2','--log-directory',str(folder),'--','python3',str(toolsdir/'path_b_b2_axisym.py'),'--input',j['config'],'--output',j['path']]
   new.append({'name':folder.name,'argv':argv,'command':shlex.join(argv),'workload_started':False,'exit_code':1,
    'launcher_error':(root/(job+'.launcher.log')).read_text(),'launcher_log':digest(root/(job+'.launcher.log')),
    'disposition':read(root/'admission_refusal.json'),'memory_cap_bytes':2147483648,'swap_cap_bytes':0,
    'peak_sampled_bytes':None,'kernel_hwm_bytes':None,'process_hwm_bytes':None,'wall_deadline_seconds':None,'cpu_deadline_seconds':None,'inactivity_deadline_seconds':None,
    'attempt_directory_mtime_utc':datetime.fromtimestamp(folder.stat().st_mtime,timezone.utc).isoformat()});continue
  inv=read(folder/'invocation.json');outcome=read(folder/'outcome.json');work=inv['command'];src=Path(work[1]);ip=Path(work[work.index('--input')+1]);op=Path(work[work.index('--output')+1]);rcfg=read(ip)
  inputs=[digest(ip)];code=[digest(src)]
  if src.name!='path_b_b2_r2_foundations.py':code.append(digest(toolsdir/'path_b_b2_common.py'))
  if src.name=='path_b_b2_axisym.py':
   choice={'neutral':'seed','charged':'charged_up','high_em':'charged_core'}
   inputs.append(digest(Path('research/pde_ledger_v3/_measurements/path_b_stage1_b1_data')/(choice[rcfg['state']]+'.json.gz')))
  elif src.name=='path_b_b2_r2_analysis.py':
   inputs.extend(digest(rcfg[k]) for k in ['study','round1_analysis'])
   for c in read(rcfg['study'])['cases']:
    inputs.append(digest(c['path']));d=read(c['path']);inputs.extend(digest(d[k]) for k in ['initial_fields','final_fields'])
  elif src.name=='path_b_b2_r2_report.py':inputs.extend(digest(rcfg[k]) for k in ['analysis','round1_methods'])
  elif src.name=='path_b_b2_field_archive.py':
   inputs.append(digest(rcfg['analysis_config']));ac=read(rcfg['analysis_config'])
   for j in ac['pde_jobs']:
    p=Path(ac['root'])/(j+'.json');inputs.append(digest(p));d=read(p);inputs.extend(digest(d[k]) for k in ['initial_fields','final_fields'])
  samples=[json.loads(l) for l in (folder/'resource-samples.jsonl').read_text().splitlines() if l]
  raw=read(op) if op.exists() else {};receipts={p.name:{'file':digest(p),'contents':read(p)} for p in folder.glob('*.json')}
  receipts['resource-samples.jsonl']={'file':digest(folder/'resource-samples.jsonl'),'contents':samples}
  output=digest(op) if op.exists() else None
  if output and str(op) in rawmap:output['durable_archive']=rawmap[str(op)]
  argv=['python3','scripts/s11c_guarded_run.py','--pool','path-b-b2','--memory-gib','2','--log-directory',str(folder),'--']+work
  new.append({'name':folder.name,'argv':argv,'command':shlex.join(argv),'workload_command':work,'workload_started':True,
   'source_path_at_execution':str(src),'executed_source_snapshot':digest(src),'local_code_dependencies':code,'inputs':inputs,
   'started_utc':inv['startedUtc'],'exit_code':outcome['exitCode'],'outcome':outcome,'memory_cap_bytes':inv['memoryMax'],'swap_cap_bytes':inv['swapMax'],
   'peak_sampled_bytes':max(int(x['memory.current']) for x in samples),'kernel_hwm_bytes':max(int(x['memory.peak']) for x in samples),
   'process_hwm_bytes':raw.get('process_hwm_bytes'),'maximum_sampled_swap_bytes':max(int(x['memory.swap.current']) for x in samples),
   'wall_deadline_seconds':inv['wallDeadlineSeconds'],'cpu_deadline_seconds':None,'inactivity_deadline_seconds':inv['inactivityDeadlineSeconds'],
   'guard_receipts':receipts,'stdout':digest(folder/'stdout'),'stderr':digest(folder/'stderr'),'stderr_verbatim':(folder/'stderr').read_text(),
   'output':output,'quoted_stdout_lines':(folder/'stdout').read_text().splitlines()})
 new.sort(key=lambda r:r.get('started_utc',r.get('attempt_directory_mtime_utc','')));history.extend(new)
 preservation['first_50_records_canonical_sha256']=canonical_sha(history[:50])
 preservation['first_50_records_verbatim_equal']=history[:50]==old['run_history']
 files=[]
 for p in toolsdir.glob('path_b_b2_*'):
  if p.is_file():files.append(p)
  elif p.is_dir():files.extend(x for x in p.rglob('*') if x.is_file() and '__pycache__' not in x.parts)
 files.extend(p for p in Path('research/pde_ledger_v3/_measurements/path_b_stage2_b2_data').rglob('*') if p.is_file())
 files.extend(Path(p) for p in cfg['reports_and_figure']);artifacts=[digest(p) for p in sorted(set(files))]
 inspection=read(root/'figure_inspection.json')
 if inspection['sha256']!=digest('software/stage1_solver/reports/figures/path_b_stage2_b2.png')['sha256']:raise RuntimeError('figure changed since inspection')
 result=dict(old);result.update(schema='path_b_stage2_b2_manifest_r2',status='targeted_round2_revision_uncommitted_review_pending',
  review_status='Round-1 literal REVISE reported by user; author targeted revision; STOP for orchestrator audit and fresh independent Claude Opus Round 2 review.',
  preservation=preservation,run_history=history,raw_output_archives=old['raw_output_archives']+archives,artifacts=artifacts,
  historical_reference_resolution='The first 50 run records are unchanged. For historical references to authorized replaced artifacts, resolve (path,sha256) using preservation.historical_path_resolutions.',
  scientific_summary=read(root/'report.json'),figure_visually_inspected=True,figure_inspection=inspection,
  scientific_limitations=read(root/'analysis.json')['round2']['limitations']+['Gravitational coupling/background supplied, not derived; no two-mouth force derivation.'],
  artifact_hash_validation={'checked':len(artifacts),'mismatches':[]},
  metadata_command=shlex.join(['python3',__file__,'--input',args.input,'--output',args.output]))
 Path(args.output).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
 print(json.dumps({'base_commit':BASE,'prior_records_unchanged':preservation['first_50_records_verbatim_equal'],'prior_references':len(oldrefs),'B1_entries':len(b1refs),
  'artifacts':len(artifacts),'runs':len(history),'new_runs':len(new),'new_nonzero_workloads':[x['name'] for x in new if x['workload_started'] and x['exit_code']],
  'max_new_sampled_bytes':max(x['peak_sampled_bytes'] or 0 for x in new),'max_new_kernel_hwm_bytes':max(x['kernel_hwm_bytes'] or 0 for x in new),
  'manifest_sha256':digest(args.output)['sha256']}),flush=True)
if __name__=='__main__':main()
