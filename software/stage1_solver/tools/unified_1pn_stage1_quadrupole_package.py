"""Extend the existing thirteen-run manifest without replay or altering prior records."""
import argparse
import copy
import hashlib
import json
import subprocess
from pathlib import Path


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args();cfg=json.loads(a.input.read_text())
    sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
    read=lambda p:json.loads(Path(p).read_text())
    oldpath=Path(cfg['prior_manifest']);oldbytes=oldpath.read_bytes();old=json.loads(oldbytes);records=copy.deepcopy(old['runs']);previous=copy.deepcopy(old)
    previous.pop('runs');ok=True;oldchecks=[]
    for record in records:
        checks={p:sha(p)==expected for p,expected in record['sha256'].items()}
        raw={'prior_run':record['name'],'pinned_file_checks':checks};print(json.dumps(raw),flush=True);oldchecks.append(raw);ok=ok and all(checks.values())
    for foldername in cfg['new_logs']:
        folder=Path(foldername);inv=read(folder/'invocation.json');out=read(folder/'outcome.json');cmd=inv['command'];source=Path(cmd[1]);inp=Path(cmd[cmd.index('--input')+1]);resultpath=Path(cmd[cmd.index('--output')+1]);result=read(resultpath)
        files=[source,inp,resultpath,Path('scripts/s11c_guarded_run.py')]
        checks={'source':sha(source)==result['source_sha256'],'input':sha(inp)==result['input_sha256']}
        for dep,h in result.get('dependency_sha256',{}).items():files.append(Path(dep));checks[dep]=sha(dep)==h
        samples=[json.loads(s) for s in (folder/'resource-samples.jsonl').read_text().splitlines() if s.strip()]
        peak=max((int(s.get('memory.peak',0)) for s in samples),default=0)
        raw={'run':folder.name,'exit_code':out['exitCode'],'hash_checks':checks,'limits_verified':out['limitsVerified'],'cap_bytes':inv['memoryMax'],'swap_bytes':inv['swapMax'],'wall_deadline':inv.get('wallDeadlineSeconds'),'inactivity_deadline':inv.get('inactivityDeadlineSeconds'),'observed_peak_bytes':peak};print(json.dumps(raw),flush=True)
        ok=ok and out['exitCode']==0 and all(checks.values()) and out['limitsVerified'] and inv['swapMax']==0 and inv.get('wallDeadlineSeconds') is None and inv.get('inactivityDeadlineSeconds') is None
        records.append({'name':folder.name,'guard_command':['python3','scripts/s11c_guarded_run.py','--pool',inv['pool'],'--memory-gib',str(inv['memoryMax']//1024**3),'--log-directory',str(folder),'--']+cmd,
                        'invocation':inv,'outcome':out,'effective_limits':read(folder/'effective-limits.json'),'duration_validation':read(folder/'duration-validation.json'),
                        'started_utc':inv['startedUtc'],'last_resource_sample_utc':samples[-1]['utc'] if samples else None,'observed_peak_bytes':peak,
                        'sha256':{str(p):sha(p) for p in files},'stdout_path':str(folder/'stdout'),'stdout_sha256':sha(folder/'stdout'),'stdout_bytes':(folder/'stdout').stat().st_size,
                        'literal_stdout':(folder/'stdout').read_text().splitlines(),'checks':raw})
    head=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()
    locked=subprocess.check_output(['git','diff','--name-only','--','research/papers/gliding_mouth_0pn/','research/papers/two_sided_charge_light/'],text=True).splitlines()
    q=read(cfg['measurement']);radiation=next(r for r in q['rows'] if r['test']=='radiation_summary');summary=read(cfg['summary'])
    scope={'HEAD':head,'base_commit':cfg['base_commit'],'locked_tracked_diff':locked,'prior_run_count':len(old['runs']),'run_count':len(records),
           'prior_records_preserved':records[:len(old['runs'])]==old['runs'],'prior_pinned_checks':oldchecks,
           'status':'authorized conserved mass-quadrupole companion completed; finite-resolution radiation comparison; independent review pending'}
    print(json.dumps({'test':'extension_scope',**scope}),flush=True)
    paths=list(dict.fromkeys(list(old['artifact_sha256'])+cfg['artifacts']))
    obj=copy.deepcopy(old);obj.update(status=scope['status'],runs=records,scope_checks=scope,artifact_sha256={p:sha(p) for p in paths},
       previous_package_metadata=previous,previous_package_sha256=hashlib.sha256(oldbytes).hexdigest(),
       companion={'measurement':cfg['measurement'],'summary':cfg['summary'],'radiation_summary':radiation,'boundary_summary':summary['boundary'],
                  'authorization':'User-approved full four-conserved mass-quadrupole companion; retain thirteen prior guarded runs without replay.',
                  'old_stress_control_sha256':sha(cfg['old_wave']),'preflight_sha256':sha(cfg['preflight'])},
       package_source_sha256=sha(__file__),package_input_sha256=sha(a.input),
       remaining=['Imposed TT, prescribed signed source, and declared T1 normalization are not emergent microscopic tensor gravity or a freely evolving binary.',
                  'One companion grid: percent-level finite-radius/discretization/periodic deviations remain. End-window face-energy diagnostics are not local outward-flux or rigorous infinite-space error bounds.',
                  'No closed internal EM/support completion for non-metric S2.',
                  'Pulsar curves remain sensitivity templates; finite-range Cassini/perihelion templates are not refitted exclusions.',
                  'Microscopic tensor constraints, nonlinear self-coupling, clock/ruler/thickness laws and formal independent review remain open.'])
    a.output.write_text(json.dumps(obj,indent=2)+'\n')
    if not ok or locked or not head.startswith(cfg['base_commit']) or len(old['runs'])!=13 or not scope['prior_records_preserved']:
        raise RuntimeError('Provenance/scope validity stop after raw emission')


if __name__=='__main__':main()
