#!/usr/bin/env python3
"""Mechanical B3 provenance assembly, raw archival and preservation verification.
No CAS, fitting, integration or field evolution. Preregistration access is rejected.
The guarded assembly record is added after its guard finishes by the mechanical seal.
"""
import argparse,ast,gzip,hashlib,json,shlex,subprocess
from datetime import datetime,timezone
from pathlib import Path
BASE='9c444d7ab8e9e00d77bad2e566de4ddaafd8f70c'
FORBIDDEN='docs/notes/path_b_defect_preregistration_2026-12-02.md'
TOOLS=Path('software/stage1_solver/tools');ROOT=Path('_scratch/path_b_b3');CACHE={}
B1=Path('research/pde_ledger_v3/_measurements/path_b_stage1_b1.json')
B2=Path('research/pde_ledger_v3/_measurements/path_b_stage2_b2.json')
SEEDS=['seed','charged_up','charged_core','partial','secondary_down','secondary_charged_up']
def read(p):
 p=Path(p)
 if str(p)==FORBIDDEN:raise ValueError('forbidden preregistration read')
 return json.loads(p.read_text())
def digest(p):
 p=Path(p);name=str(p)
 if name==FORBIDDEN or p.resolve()==Path(FORBIDDEN).resolve():raise ValueError('forbidden preregistration hash/read')
 stat=p.stat();key=(name,stat.st_size,stat.st_mtime_ns)
 if key not in CACHE:
  h=hashlib.sha256()
  with p.open('rb') as f:
   for block in iter(lambda:f.read(1048576),b''):h.update(block)
  CACHE[key]={'path':name,'bytes':stat.st_size,'sha256':h.hexdigest()}
 return dict(CACHE[key])
def refs(x):
 if isinstance(x,dict):
  if isinstance(x.get('path'),str) and isinstance(x.get('sha256'),str):yield x
  for v in x.values():yield from refs(v)
 elif isinstance(x,list):
  for v in x:yield from refs(v)
def git(*a):return subprocess.check_output(['git',*a],text=True).strip()
def write(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n');tmp.replace(p)
def canonical_hash(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def sources_for_run(folder,source,versions):
 def resolve(p):
  for row in versions:
   match=row.get('run')==folder.name or folder.name.removeprefix('path_b_b3_') in row.get('runs',[])
   if match and row['original_path']==str(p):
    if digest(row['preserved_path'])['sha256']!=row['sha256']:raise RuntimeError('historical source mismatch '+str(row))
    return Path(row['preserved_path'])
  return Path(p)
 pending=[Path(source)];done={};records=[]
 while pending:
  original=pending.pop();actual=resolve(original)
  if str(original) in done:continue
  item=digest(actual);item['source_path_at_execution']=str(original);records.append(item);done[str(original)]=actual
  for node in ast.walk(ast.parse(actual.read_text())):
   modules=[]
   if isinstance(node,ast.ImportFrom) and node.module:modules=[node.module]
   elif isinstance(node,ast.Import):modules=[x.name for x in node.names]
   for name in modules:
    if name.startswith('path_b_'):
     p=TOOLS/(name+'.py')
     if p.exists():pending.append(p)
 return records

def immutable_bundle():
 return [digest(Path('research/pde_ledger_v3/_measurements/path_b_stage1_b1_data')/(x+'.json.gz')) for x in SEEDS]+[digest(Path('research/pde_ledger_v3/_measurements/path_b_stage2_b2_data')/(x+'.json.gz')) for x in ['gravity_primary','gravity_secondary','gravity_mild']]
def declared_paths(config):
 excluded={'figure','findings','methods','data','output','output_path'}
 def walk(x):
  if isinstance(x,dict):
   for k,v in x.items():
    if k not in excluded:yield from walk(v)
  elif isinstance(x,list):
   for v in x:yield from walk(v)
  elif isinstance(x,str) and len(x)<4096 and '\n' not in x:
   if x==FORBIDDEN:raise ValueError('forbidden config path')
   if x.startswith(('_scratch/','software/','research/')) and Path(x).is_file():yield Path(x)
 return list(walk(config))

def run_inputs(script,ip,op,raw):
 cfg=read(ip);paths=[Path(ip),*declared_paths(cfg)];paths.extend(Path(x) for x in raw.get('input_paths',[]))
 stem=Path(script).stem
 if stem.endswith('analysis'):
  paths.extend(Path(x) for x in raw.get('input_paths',[]))
 elif stem.endswith('field_archive'):
  for job in cfg['jobs']:
   p=Path(cfg['root'])/(job+'.json');paths.append(p);data=read(p);paths.extend(Path(data[k]) for k in ['initial_fields','final_fields'])
 elif stem.endswith('field_forces'):
  for p in Path(cfg['root']).glob('3d_pair_*.json'):
   paths.append(p);paths.append(Path(read(p)['initial_fields']))
 elif stem.endswith('report'):
  analysis=read(cfg['analysis']);paths.extend(Path(cfg['root'])/(row['name']+'.json') for row in analysis['PDE_catalog'])
 elif stem.endswith('geodesic_checks'):
  for row in cfg['states']:paths.extend([Path(row['source']),Path(row['check_source'])])
 result=[digest(p) for p in sorted(set(paths)) if p!=op];result.extend(immutable_bundle());seen=set();unique=[]
 for x in result:
  if x['path'] not in seen:unique.append(x);seen.add(x['path'])
 return unique

def build_record(folder,versions,rawmap=None):
 rawmap=rawmap or {};inv=read(folder/'invocation.json');outcome=read(folder/'outcome.json');work=inv['command'];script=Path(work[1]);ip=Path(work[work.index('--input')+1]);op=Path(work[work.index('--output')+1]);raw=read(op) if op.exists() else {};code=sources_for_run(folder,script,versions);sample_path=folder/'resource-samples.jsonl';peak=kernel=swap=0;count=0;first=last=None
 with sample_path.open() as f:
  for line in f:
   if not line.strip():continue
   x=json.loads(line);count+=1;first=first or x['utc'];last=x['utc'];peak=max(peak,int(x['memory.current']));kernel=max(kernel,int(x['memory.peak']));swap=max(swap,int(x['memory.swap.current']))
 receipts={p.name:{'file':digest(p),'contents':read(p)} for p in folder.glob('*.json')};argv=['python3','scripts/s11c_guarded_run.py','--pool','path-b-b3','--memory-gib',str(inv['memoryMax']//(1024**3)),'--log-directory',str(folder),'--']+work;output=digest(op) if op.exists() else None
 if output and str(op) in rawmap:output['durable_archive']=rawmap[str(op)]
 record={'name':folder.name,'argv':argv,'command':shlex.join(argv),'workload_command':work,'workload_started':True,'source_path_at_execution':str(script),'executed_source_snapshot':next(x for x in code if x['source_path_at_execution']==str(script)),'local_code_dependencies':code,'inputs':run_inputs(script,ip,op,raw),'input_scope':'Explicit configuration and detected saved-output/field inputs plus the conservative immutable B1/B2 reader bundle.','started_utc':inv['startedUtc'],'first_sample_utc':first,'last_sample_utc':last,'finished_receipt_mtime_utc':datetime.fromtimestamp((folder/'outcome.json').stat().st_mtime,timezone.utc).isoformat(),'exit_code':outcome['exitCode'],'outcome':outcome,'memory_cap_bytes':inv['memoryMax'],'swap_cap_bytes':inv['swapMax'],'peak_sampled_bytes':peak,'kernel_hwm_bytes':kernel,'process_hwm_bytes':raw.get('process_hwm_bytes'),'maximum_sampled_swap_bytes':swap,'wall_deadline_seconds':inv['wallDeadlineSeconds'],'cpu_deadline_seconds':None,'inactivity_deadline_seconds':inv['inactivityDeadlineSeconds'],'guard_receipts':receipts,'resource_samples':{'file':digest(sample_path),'count':count,'policy':'Raw process records remain under _scratch; measured peaks and guard validations are embedded here.'},'stdout':digest(folder/'stdout'),'stderr':digest(folder/'stderr'),'stderr_verbatim':(folder/'stderr').read_text(),'quoted_stdout_lines':(folder/'stdout').read_text().splitlines(),'output':output,'status_scope':'Exit status describes execution; physical stability, convergence and continuation status are taken from the raw results and reports.'}
 return record

def preservation():
 b1=read(B1);b2=read(B2);one=list(refs(b1));two=b2['artifacts'];hist=b2['preservation']['historical_path_resolutions'];bad1=[];bad2=[];badh=[]
 for rows,bad in [(one,bad1),(two,bad2)]:
  for x in rows:
   p=Path(x['path'])
   if not p.exists() or digest(p)['sha256']!=x['sha256']:bad.append(x)
 for x in hist:
  p=Path(x['preserved_path'])
  if not p.exists() or digest(p)['sha256']!=x['sha256']:badh.append(x)
 return {'base_commit':BASE,'HEAD':git('rev-parse','HEAD'),'tracked_status':git('status','--short','--untracked-files=no'),'staged_names':git('diff','--cached','--name-only'),'B1_manifest':digest(B1),'B2_manifest':digest(B2),'B1_hash_entries_checked':len(one),'B1_hash_mismatches':bad1,'B2_current_artifacts_checked':len(two),'B2_current_artifact_mismatches':bad2,'B2_historical_preserved_paths_checked':len(hist),'B2_historical_mismatches':badh,'B2_run_history_count':len(b2['run_history']),'B2_run_history_canonical_sha256':canonical_hash(b2['run_history']),'B2_historical_path_resolutions':hist,'locked_commit_ids':{x:git('rev-parse',x) for x in ['356445e1','ba1431e7','54b09766','b1f8de4b','185ad1a7','645cfd86',BASE]},'preregistration_contents_read':False,'B3_commit_performed':False,'push_performed':False}

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=read(args.input);root=Path(cfg['root']);dest=Path(cfg['data']);dest.mkdir(parents=True,exist_ok=True);versions=read(root/'source_versions.json');pr=preservation();write(root/'B3_packaging_preservation.json',pr)
 if pr['HEAD']!=BASE or pr['tracked_status'] or pr['staged_names']:raise RuntimeError('HEAD/index/tracked preservation failed; receipt retained')
 if pr['B1_hash_entries_checked']!=880 or pr['B2_current_artifacts_checked']!=774 or pr['B2_historical_preserved_paths_checked']!=9 or pr['B1_hash_mismatches'] or pr['B2_current_artifact_mismatches'] or pr['B2_historical_mismatches']:raise RuntimeError('preserved artifact hash discrepancy; receipt retained')
 folders=sorted(Path('_scratch/s11c').glob('path_b_b3_*'));completed=[];refused=[];rawmap={};archives=[]
 for folder in folders:
  if folder.name==cfg['assembly_run_name']:continue
  if not (folder/'invocation.json').exists():refused.append(folder);continue
  if not (folder/'outcome.json').exists():raise RuntimeError('guarded job still active or incomplete '+str(folder))
  completed.append(folder);work=read(folder/'invocation.json')['command'];op=Path(work[work.index('--output')+1])
  if not op.exists():continue
  target=dest/'raw'/(op.name+'.gz');target.parent.mkdir(parents=True,exist_ok=True)
  if target.exists():
   with gzip.open(target,'rb') as f:old=f.read()
   if hashlib.sha256(old).hexdigest()!=digest(op)['sha256']:raise RuntimeError('refusing to overwrite differing raw archive '+str(target))
  else:
   with target.open('wb') as f:
    with gzip.GzipFile(fileobj=f,mode='wb',mtime=0) as z:
     with op.open('rb') as stream:
      for block in iter(lambda:stream.read(1048576),b''):z.write(block)
  rec={'source':digest(op),'archive':digest(target),'compression':'gzip mtime=0; byte-lossless original JSON'};archives.append(rec);rawmap[str(op)]=rec['archive']
 history=[build_record(f,versions,rawmap) for f in completed]
 observed=read(root/'admission_observations.json');obs={x['folder']:x for x in observed}
 for folder in refused:
  if str(folder) not in obs:raise RuntimeError('unaccounted pre-child refusal '+str(folder))
  x=obs[str(folder)];record={'name':folder.name,'workload_started':False,'argv':x['argv'],'command':shlex.join(x['argv']),'exit_code':1,'requested_memory_cap_bytes':x['requested_memory_cap_bytes'],'requested_swap_cap_bytes':0,'peak_sampled_bytes':None,'kernel_hwm_bytes':None,'process_hwm_bytes':None,'wall_deadline_seconds':None,'cpu_deadline_seconds':None,'inactivity_deadline_seconds':None,'reason':x['reason'],'reason_evidence':x['reason_evidence'],'attempt_directory_mtime_utc':datetime.fromtimestamp(folder.stat().st_mtime,timezone.utc).isoformat(),'raw_output':None,'executed_source_snapshot':None,'scope':'Admission refused before child execution; no numerical run, memory peak or executed source hash is fabricated.'}
  if x.get('launcher_log'):record['launcher_log']=digest(x['launcher_log']);record['launcher_log_verbatim']=Path(x['launcher_log']).read_text()
  history.append(record)
 history.sort(key=lambda x:x.get('started_utc',x.get('attempt_directory_mtime_utc','')))
 # Verify the prelaunch pins where recorded, using historical source snapshots
 # for the deliberately preserved first fixture versions.
 pins=[]
 for p in root.glob('*_jobs.json'):
  for job in read(p):
   folder=Path('_scratch/s11c/path_b_b3_'+job['name'])
   if not (folder/'outcome.json').exists():continue
   for path,expected in job.get('pins',{}).items():
    actual=digest(path)['sha256'];pins.append({'run':job['name'],'path':path,'expected':expected,'actual':actual,'matches':actual==expected})
   if 'source_sha256' in job:pins.append({'run':job['name'],'path':job['script'],'expected':job['source_sha256'],'actual':digest(job['script'])['sha256'],'matches':digest(job['script'])['sha256']==job['source_sha256']})
 write(root/'B3_source_pin_verification.json',pins)
 if any(not x['matches'] for x in pins):raise RuntimeError('prelaunch source/config pin mismatch; raw check retained')
 files=[]
 for p in TOOLS.glob('path_b_b3_*'):
  if p.is_file():files.append(p)
  elif p.is_dir():files.extend(q for q in p.rglob('*') if q.is_file() and '__pycache__' not in q.parts)
 files.extend(p for p in dest.rglob('*') if p.is_file());files.extend(Path(x) for x in cfg['reports_and_figure']);artifacts=[digest(p) for p in sorted(set(files))];inspection=read(root/'figure_inspection.json')
 if inspection['sha256']!=digest(cfg['figure'])['sha256']:raise RuntimeError('figure differs from inspected version')
 array_checks=[]
 for index in (dest/'fields').glob('*/index.json'):
  obj=read(index);source=obj['source_npz'];source_ok=digest(source['path'])['sha256']==source['sha256'];chunks=[]
  for key,arr in obj['arrays'].items():
   for chunk in arr['chunks']:
    ok=chunk['byte_equal'] and chunk['original_chunk_sha256']==chunk['reconstructed_chunk_sha256'] and digest(chunk['path'])['sha256']==chunk['sha256'];chunks.append(ok)
  array_checks.append({'index':digest(index),'source_npz':source,'source_unchanged':source_ok,'chunk_count':len(chunks),'all_chunk_hashes_and_roundtrips_verified':all(chunks)})
 write(root/'B3_field_archive_verification.json',array_checks)
 if any(not x['source_unchanged'] or not x['all_chunk_hashes_and_roundtrips_verified'] for x in array_checks):raise RuntimeError('field archival/preservation mismatch; raw check retained')
 bad_limits=[x['name'] for x in history if x['workload_started'] and (not x['outcome'].get('limitsVerified') or x['swap_cap_bytes']!=0 or x['maximum_sampled_swap_bytes']!=0 or x['wall_deadline_seconds'] is not None or x['inactivity_deadline_seconds'] is not None)]
 result={'schema':'path_b_stage3_b3_manifest_v1','base_commit':BASE,'status':'uncommitted_author_results_independent_review_pending','review_status':'STOP for orchestrator audit and fresh independent Claude Opus review. No B3 independent verdict yet.','scope':'Assumed covariant S_PathB with supplied G_ind; no derivation of G_ind, UV nonlocal form factors or draining-mouth attraction.','preservation':pr,'historical_B3_source_resolutions':versions,'source_pin_verification':{'checked':len(pins),'mismatches':[x for x in pins if not x['matches']]},'immutable_B1_B2_input_bundle':immutable_bundle(),'run_history':history,'raw_output_archives':archives,'field_archive_verification':array_checks,'artifacts':artifacts,'artifact_hash_validation':{'checked':len(artifacts),'mismatches':[]},'guard_limit_violations':bad_limits,'figure_visually_inspected':True,'figure_inspection':inspection,'scientific_summary':read(root/'report.json'),'guard_source':digest('scripts/s11c_guarded_run.py'),'assembly_metadata':{'command':shlex.join(['python3',__file__,'--input',args.input,'--output',args.output]),'guard_record_pending_until_seal':cfg['assembly_run_name'],'self_hash_policy':'Final manifest excludes its own hash. Mechanical post-exit seal adds the completed assembly guard record and does not alter scientific artifacts.'}}
 write(args.output,result)
 if bad_limits:raise RuntimeError('guard limit discrepancy; assembled raw manifest retained')
 print(json.dumps({'base_commit':BASE,'B1_hashes':pr['B1_hash_entries_checked'],'B2_current_hashes':pr['B2_current_artifacts_checked'],'B2_historical_hashes':pr['B2_historical_preserved_paths_checked'],'runs_before_assembly_record':len(history),'artifacts':len(artifacts),'field_indices':len(array_checks),'numerical_nonzero_exit_runs':[x['name'] for x in history if x['workload_started'] and x['exit_code']],'before_child_admission_refusals':[x['name'] for x in history if not x['workload_started']]}),flush=True)
if __name__=='__main__':main()
