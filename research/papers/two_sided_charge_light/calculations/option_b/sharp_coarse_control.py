#!/usr/bin/env python3
"""Run the byte-preserved sharp solver at the authorized third mesh.

Run under the package's shared guard; this is post-baseline author work, not review.
"""
import argparse, hashlib, json, subprocess, sys
from pathlib import Path

def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    config=a.input.resolve();output=a.output.resolve()
    if output.exists():raise SystemExit('Refusing to replay/overwrite an existing control output')
    solver=Path(__file__).resolve().parent/'optics/sharp_solver_archived.py'
    provenance={'status':'author-written post-baseline supplement; not yet independently reviewed','baseline':'3b9e18415017f3dcdee0f21771ab17ce8290fef8','input_sha256':hashlib.sha256(config.read_bytes()).hexdigest(),'solver_sha256':hashlib.sha256(solver.read_bytes()).hexdigest(),'wrapper_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'command':[sys.executable,str(solver),'--input',str(config),'--output',str(output)]}
    print(json.dumps({'test':'post_baseline_provenance',**provenance}),flush=True)
    result=subprocess.run(provenance['command'])
    if output.exists():
        d=json.loads(output.read_text());d['post_baseline_provenance']=provenance;d['child_exit_code']=result.returncode;output.write_text(json.dumps(d,indent=2)+'\n')
    raise SystemExit(result.returncode)
if __name__=='__main__':main()
