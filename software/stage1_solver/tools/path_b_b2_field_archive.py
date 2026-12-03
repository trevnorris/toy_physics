#!/usr/bin/env python3
"""Lossless numeric-JSON archival of ignored local field snapshots.

No evolution, differentiation, integration or physical-value test. Original
NPZ files remain local; durable JSON contains explicit numeric arrays.
"""
import argparse,gzip,hashlib,json
from pathlib import Path
import numpy as np
from path_b_b2_common import BASE,emit
def digest(p):return {'path':str(p),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());ac=json.loads(Path(cfg['analysis_config']).read_text())
 root=Path(ac['root']);dest=Path(cfg['data']);dest.mkdir(parents=True,exist_ok=True);out={'base_commit':BASE,'archives':[],'physics_target_assertions':0}
 for job in ac['pde_jobs']:
  row=json.loads((root/(job+'.json')).read_text())
  for field in ['initial_fields','final_fields']:
   src=Path(row[field]);target=dest/(src.stem+'.fields.json.gz');arrays={};checks=[]
   with np.load(src) as data:
    for key in data.files:
     arr=data[key];obj={'dtype':str(arr.dtype),'shape':list(arr.shape)}
     if np.iscomplexobj(arr):obj.update({'real':arr.real.tolist(),'imag':arr.imag.tolist()})
     else:obj['data']=arr.tolist()
     arrays[key]=obj
   payload={'schema':'path_b_numeric_field_arrays_v1','source_npz':digest(src),'arrays':arrays}
   raw=json.dumps(payload,separators=(',',':'),allow_nan=False).encode();target.write_bytes(gzip.compress(raw,mtime=0))
   # Re-read the actual compressed archive; exact array bytes, not tolerances.
   recovered=json.loads(gzip.decompress(target.read_bytes()))
   with np.load(src) as original:
    for key,obj in recovered['arrays'].items():
     if 'data' in obj:arr=np.asarray(obj['data'],dtype=obj['dtype'])
     else:
      arr=np.empty(obj['shape'],dtype=obj['dtype']);arr.real=np.asarray(obj['real']);arr.imag=np.asarray(obj['imag'])
     checks.append({'array':key,'dtype':obj['dtype'],'shape':obj['shape'],
      'original_array_sha256':hashlib.sha256(original[key].tobytes()).hexdigest(),
      'reconstructed_array_sha256':hashlib.sha256(arr.tobytes()).hexdigest(),
      'byte_equal':arr.tobytes()==original[key].tobytes()})
   record={'source':digest(src),'archive':digest(target),'compression':'gzip numeric JSON; array bytes preserved, NPZ ZIP-container metadata not copied',
    'array_checks':checks};out['archives'].append(record);emit(args.output,out)
   print(json.dumps({'source':str(src),'archive':str(target),'array_checks':checks}),flush=True)
   if not all(x['byte_equal'] for x in checks):raise RuntimeError('mechanical serialization mismatch; raw archive retained')
   del arrays,recovered,payload,raw,checks
if __name__=='__main__':main()
