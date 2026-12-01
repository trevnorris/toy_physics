"""Read-only evidence packaging for the partial structural preflight."""
import argparse
import hashlib
import json
from pathlib import Path


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--input',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args(); cfg=json.loads(args.input.read_text()); d=Path(cfg['guard_log'])
    read=lambda p:json.loads(Path(p).read_text())
    sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
    inv=read(d/'invocation.json'); out=read(d/'outcome.json'); cmd=inv['command']
    source=Path(cmd[1]); inp=Path(cmd[cmd.index('--input')+1]); resultpath=Path(cmd[cmd.index('--output')+1]); result=read(resultpath)
    raw={'test':'preflight_provenance','exit_code':out['exitCode'],'source_matches':sha(source)==result['source_sha256'],'input_matches':sha(inp)==result['input_sha256'],'limits_verified':out['limitsVerified'],'memory_cap_bytes':inv['memoryMax'],'swap_cap_bytes':inv['swapMax'],'wall_deadline':inv.get('wallDeadlineSeconds'),'inactivity_deadline':inv.get('inactivityDeadlineSeconds')}
    print(json.dumps(raw),flush=True)
    record={'base_commit':cfg['base_commit'],'status':'Partial structural preflight only; stopped before four-experiment/live benchmark completion','review':'pending; no formal review launched','guard_command':['python3','scripts/s11c_guarded_run.py','--pool',inv['pool'],'--memory-gib',str(inv['memoryMax']//1024**3),'--log-directory',str(d),'--']+cmd,'checks':raw,'outcome':out,'effective_limits':read(d/'effective-limits.json'),'duration_validation':read(d/'duration-validation.json'),'literal_stdout':(d/'stdout').read_text().splitlines(),'source_input_output_sha256':{str(p):sha(p) for p in [source,inp,resultpath,Path('scripts/s11c_guarded_run.py')]},'artifact_sha256':{p:sha(p) for p in cfg['artifacts']},'source_evidence_sha256':result['evidence_sha256'],'packager_sha256':sha(__file__),'not_run':['S1 full two-body action derivation','S2 PPN extraction','S3 ringing dynamics','ambient slab and density-floor quantitative scans','T2 complete nonlinear/ghost ablation','T3 joint experimental exclusion','all Experiment 4 orbit,ray and wave PDE runs']}
    args.output.write_text(json.dumps(record,indent=2)+'\n')
    if out['exitCode'] or not raw['source_matches'] or not raw['input_matches'] or inv['swapMax'] or not out['limitsVerified']:
        raise RuntimeError('Run/provenance validation failed after raw emission')

if __name__=='__main__':main()
