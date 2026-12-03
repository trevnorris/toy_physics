#!/usr/bin/env python3
"""Verbatim stored-object export for the manifest's quoted evidence lines.

No physical computation, substitution, assertion or numerical solve occurs.
The original derivation/output hashes are separately retained in run history.
"""
import argparse,json,resource
from pathlib import Path
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text())
 root=Path(cfg['root']);out={'base_commit':cfg['base_commit'],'verbatim_stored_objects':{}}
 for name,keys in cfg['objects'].items():
  data=json.loads((root/(name+'.json')).read_text());selected={k:data[k] for k in keys}
  out['verbatim_stored_objects'][name]=selected
  print(json.dumps({'source':str(root/(name+'.json')),'objects':selected}),flush=True)
 out['process_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
 Path(args.output).write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
