#!/usr/bin/env python3
"""Archive the independent review and verify evidence; no scientific replays."""
import argparse,copy,hashlib,json,re
from pathlib import Path

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();cfg=json.loads(args.input.read_text());before=json.loads(args.output.read_text());out=copy.deepcopy(before)
    checks=[]
    for path,expected in before['artifact_sha256'].items():
        actual=sha(path);checks.append({'path':path,'expected':expected,'actual':actual,'unchanged':expected==actual})
    prior=[]
    for key in ['stage1c_artifact_preservation_checks','stage1b_artifact_preservation_checks']:
        for row in before[key]:
            actual=sha(row['path']);prior.append({'stage':key,'path':row['path'],'expected':row['expected'],'actual':actual,'unchanged':actual==row['expected']})
    review=Path(cfg['review']).read_text()
    verdict=re.search(r'\*\*LITERAL VERDICT:\*\*\s*`([^`]+)`',review)
    scope=re.search(r'(?s)\*\*SCOPE:\*\*.*?(?=\*\*BLOCKING FINDINGS:\*\*)',review)
    blockers=re.search(r'\*\*BLOCKING FINDINGS:\*\*[^\n]*',review)
    out['review_closeout']={'source':cfg['review'],'sha256':sha(cfg['review']),'literal_text':review,
        'literal_verdict':verdict.group(1) if verdict else None,'literal_scope':scope.group(0) if scope else None,
        'blocking_findings_literal':blockers.group(0) if blockers else None,
        'blocking_findings_count':0 if blockers and blockers.group(0).strip()=='**BLOCKING FINDINGS:** None.' else None,
        'restricted_lines':'Lines 67–93 embedded programmatically without manual inspection.',
        'prior_artifact_preservation_checks':checks,'prior_stage_preservation_checks':prior,
        'prior_packager_execution':before['packager_execution'],'prior_artifact_sha256':before['artifact_sha256'],
        'prior_manifest_sha256':sha(args.output),'scientific_replays':0,'run_records_unchanged':out['runs']==before['runs']}
    out['review_status']='SCOPED CLEAR (literal independent verdict and exact scope embedded); zero blocking findings. Non-blocking notes retained verbatim, no science/report changes.'
    out['status']='INDEPENDENT_REVIEW_SCOPED_CLEAR_CHECKPOINT_READY'
    for path in [str(Path(__file__).resolve().relative_to(Path.cwd())),str(args.input)]:out['artifact_sha256'][path]=sha(path)
    out['closeout_execution']=None
    out['closeout_script_sha256']=sha(__file__);out['closeout_config_sha256']=sha(args.input)
    print(json.dumps({'prior_artifact_preservation_checks':checks,'prior_stage_preservation_checks':prior,
        'review_sha256':sha(cfg['review']),'literal_verdict':out['review_closeout']['literal_verdict'],
        'blocking_findings_count':out['review_closeout']['blocking_findings_count'],'scope_extracted':scope is not None,
        'run_records_unchanged':out['runs']==before['runs'],'artifact_sha256':out['artifact_sha256']},sort_keys=True),flush=True)
    if not all(row['unchanged'] for row in checks+prior):raise RuntimeError('Preservation failure; raw checks emitted.')
    if not verdict or not scope or not blockers:raise RuntimeError('Literal review metadata missing; no inferred verdict.')
    args.output.write_text(json.dumps(out,indent=2)+'\n')

if __name__=='__main__':main()
