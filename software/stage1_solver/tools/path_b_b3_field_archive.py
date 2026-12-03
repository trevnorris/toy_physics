#!/usr/bin/env python3
"""Bounded-memory lossless numeric-JSON field archival. No field evolution.
Flattened chunks preserve full shape/dtype in an index; no binary-in-JSON blobs.
The native ignored NPZ remains unchanged. Each reconstructed chunk is byte checked.
"""
import argparse,gzip,hashlib,json
from pathlib import Path
import numpy as np
from path_b_b3_common import BASE,emit

def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
 return {'path':str(p),'bytes':Path(p).stat().st_size,'sha256':h.hexdigest()}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);a=ap.parse_args();cfg=json.loads(Path(a.input).read_text());out={'base_commit':BASE,'archives':[],'physics_target_assertions':0};root=Path(cfg['root']);dest=Path(cfg['data']);dest.mkdir(parents=True,exist_ok=True)
 for name in cfg['jobs']:
  d=json.loads((root/(name+'.json')).read_text())
  for field in ['initial_fields','final_fields']:
   source=Path(d[field]);directory=dest/source.stem;directory.mkdir(parents=True,exist_ok=True);index={'schema':'path_b_chunked_numeric_arrays_v1','source_npz':digest(source),'arrays':{}};checks=[]
   with np.load(source) as arrays:
    for key in arrays.files:
     arr=arrays[key];flat=arr.reshape(-1);meta={'dtype':str(arr.dtype),'shape':list(arr.shape),'order':'C','array_sha256':hashlib.sha256(arr.tobytes()).hexdigest(),'chunks':[]};index['arrays'][key]=meta
     for lo in range(0,flat.size,cfg['chunk_elements']):
      hi=min(lo+cfg['chunk_elements'],flat.size);part=flat[lo:hi];payload={'dtype':str(arr.dtype),'flat_start':lo,'flat_stop':hi}
      if np.iscomplexobj(part):payload.update(real=part.real.tolist(),imag=part.imag.tolist())
      else:payload['data']=part.tolist()
      raw=json.dumps(payload,separators=(',',':'),allow_nan=False).encode();target=directory/(key+'.'+str(lo)+'.json.gz')
      if target.exists():raise RuntimeError('archive already exists; no overwrite')
      with target.open('wb') as f:
       with gzip.GzipFile(fileobj=f,mode='wb',mtime=0,compresslevel=6) as z:z.write(raw)
      del raw,payload
      with gzip.open(target,'rt') as f:recovered=json.load(f)
      if 'data' in recovered:new=np.asarray(recovered['data'],dtype=arr.dtype)
      else:new=np.empty(hi-lo,dtype=arr.dtype);new.real=recovered['real'];new.imag=recovered['imag']
      original_hash=hashlib.sha256(part.tobytes()).hexdigest();recovered_hash=hashlib.sha256(new.tobytes()).hexdigest();record=dict(digest(target),flat_start=lo,flat_stop=hi,original_chunk_sha256=original_hash,reconstructed_chunk_sha256=recovered_hash,byte_equal=original_hash==recovered_hash);meta['chunks'].append(record)
      if original_hash!=recovered_hash:
       index['serialization_failure']=record;emit(directory/'index.json',index);emit(a.output,out);raise RuntimeError('serialization mismatch; raw retained')
      del recovered,new
     del flat,arr
   emit(directory/'index.json',index);out['archives'].append({'source':digest(source),'index':digest(directory/'index.json'),'format':'lossless chunked explicit numeric JSON, gzip mtime=0; all array and chunk byte hashes recorded'});emit(a.output,out);print(json.dumps({'source':str(source),'index':str(directory/'index.json')}),flush=True)
if __name__=='__main__':main()
