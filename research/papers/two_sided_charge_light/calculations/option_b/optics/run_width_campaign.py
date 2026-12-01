#!/usr/bin/env python3
"""Standard-library launcher only; each numerical case gets its own shared guard.

No automatic retries, timeouts, registry edits, or cancellation of admitted jobs.
"""
import argparse,concurrent.futures,json,subprocess,sys
from pathlib import Path

def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.input.read_text());root=a.input.resolve().parents[3];out=a.output.resolve();out.relative_to(root);out.mkdir(parents=True,exist_ok=False)
    def run(case):
        name=case['name'];log=out/(name+'.log');command=[sys.executable,str(root/'scripts/s11c_guarded_run.py'),'--pool','paper2-option-b-optics','--memory-gib',str(cfg['memory_gib']),'--log-directory',str(root/'_scratch/s11c'/('option-b-'+name.replace('_','-'))),'--',sys.executable,str(root/'calculations/option_b/graded_width_sweep.py'),'--input',str(root/case['input']),'--output',str(root/case['output'])]
        with log.open('w') as f:cp=subprocess.run(command,stdout=f,stderr=subprocess.STDOUT)
        record={'name':name,'command':command,'exit_code':cp.returncode,'log':str(log)};(out/(name+'.json')).write_text(json.dumps(record,indent=2)+'\n');return record
    records=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=cfg['concurrency']) as ex:
        pending={ex.submit(run,c) for c in cfg['cases'][:cfg['concurrency']]};remaining=iter(cfg['cases'][cfg['concurrency']:]);failed=False
        while pending:
            done,pending=concurrent.futures.wait(pending,return_when=concurrent.futures.FIRST_COMPLETED)
            for f in done:
                record=f.result();records.append(record)
                if record['exit_code']!=0:failed=True
            if not failed:
                for _ in done:
                    c=next(remaining,None)
                    if c is not None:pending.add(ex.submit(run,c))
    (out/'result.json').write_text(json.dumps({'records':records,'failure':failed,'automatic_retries':False},indent=2)+'\n')
    print(json.dumps({'completed_guard_invocations':len(records),'failure':failed}),flush=True)
    if failed:raise SystemExit(1)
if __name__=='__main__':main()
