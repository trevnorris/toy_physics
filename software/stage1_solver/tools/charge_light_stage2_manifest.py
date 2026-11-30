"""Package immutable run evidence and provenance; no trajectory recomputation."""
import argparse,json,hashlib,datetime,platform,importlib.metadata
from pathlib import Path

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());records=[];issues=[]
 def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
 for name,dirname in cfg['log_directories'].items():
  d=Path(dirname);inv=json.loads((d/'invocation.json').read_text());out=json.loads((d/'outcome.json').read_text());eff=json.loads((d/'effective-limits.json').read_text());limits=json.loads((d/'limit-validation.json').read_text());duration=json.loads((d/'duration-validation.json').read_text());cmd=inv['command'];source=Path(cmd[1]);inputfile=Path(cmd[cmd.index('--input')+1]);output=Path(cmd[cmd.index('--output')+1]);result=json.loads(output.read_text());hashes={str(source):digest(source),str(inputfile):digest(inputfile),'scripts/s11c_guarded_run.py':digest(Path('scripts/s11c_guarded_run.py'))}
  if name.startswith('monopole'):
   p=Path('software/stage1_solver/tools/mouth_torsion_power.py');hashes[str(p)]=digest(p)
  transcript=d/'stdout';lines=transcript.read_text().splitlines();rows=[]
  for line in lines:
   try:r=json.loads(line)
   except ValueError:continue
   rows.append((line,r))
  evidence=[line for line,r in rows if r.get('test')!='sample'];samples=[line for line,r in rows if r.get('test')=='sample']
  if samples:evidence.extend([samples[0],samples[-1]])
  resources=[json.loads(line) for line in (d/'resource-samples.jsonl').read_text().splitlines() if line.strip()];peak=max(int(r.get('memory.peak',0)) for r in resources)
  record={'name':name,'guard_command':['python3','scripts/s11c_guarded_run.py','--pool',inv['pool'],'--memory-gib',str(inv['memoryMax']//1024**3),'--log-directory',str(d),'--']+cmd,'input_source_sha256':hashes,'source_hash_recorded_by_workload':result.get('source_sha256'),'start_utc':inv['startedUtc'],'elapsed_wall_seconds':out['wallSeconds'],'end_utc_from_start_plus_duration':(datetime.datetime.fromisoformat(inv['startedUtc'])+datetime.timedelta(seconds=out['wallSeconds'])).isoformat(),'exit_code':out['exitCode'],'peak_cgroup_memory_bytes':peak,'memory_cap_bytes':inv['memoryMax'],'swap_cap_bytes':inv['swapMax'],'limits_verified':limits['verified'],'duration_verification':duration,'effective_limits':eff,'scientific_output':{'path':str(output),'sha256':digest(output),'bytes':output.stat().st_size},'stdout':{'path':str(transcript),'sha256':digest(transcript),'bytes':transcript.stat().st_size,'literal_evidence_lines':evidence},'input_measurement_hashes_recorded_by_workload':result.get('inputs_sha256',{})}
  records.append(record);print(json.dumps({'test':'run_provenance','name':name,'exit_code':out['exitCode'],'peak_memory_bytes':peak,'source_hash_match':result.get('source_sha256')==digest(source),'swap_max':inv['swapMax'],'limits_verified':limits['verified']}),flush=True)
  if out['exitCode']!=0 or not limits['verified'] or inv['swapMax']!=0 or result.get('source_sha256')!=digest(source):issues.append(name)
 data={'base_commit':'a1dc79f9034951d37772fb29fc3e0ec47b7948ea','status':'Run set and reductions complete; optical variable-thickness mechanism unresolved; stop for review','review':'pending, no formal review launched','created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'environment':{'python':platform.python_version(),**{p:importlib.metadata.version(p) for p in ['numpy','scipy','sympy','matplotlib']}},'runs':records,'issues':issues,'remaining_physics':['physical charged-throat and compact-string realization','exact retarded post-crossing comparator beyond the instantaneous/open-mass diagnostic','converged interface-fitted variable-thickness optical scattering and local flux accounting','shared-medium gravity gates G1-G3'],'scope':'Substrate t only. Paper 1 unchanged; R4 paused step10; R3 blind. No production state loaded; no committed changes.','scheduling_history':'Initial stale reservation and later reservation-headroom refusals occurred before workloads started. The user authorized reconciliation and scheduling correction. All listed final workloads completed; no completed evolution was replayed. Process records remain under ignored _scratch/.'}
 a.output.write_text(json.dumps(data,indent=2)+'\n')
 if issues:raise RuntimeError('Provenance/guard validation failed after raw emission: '+str(issues))
if __name__=='__main__':main()
