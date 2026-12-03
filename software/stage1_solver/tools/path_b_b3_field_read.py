"""Reconstruct one exact array from a durable B3 chunked numeric index."""
import json,gzip
from pathlib import Path
import numpy as np

def read_array(index_path,key):
 index=json.loads(Path(index_path).read_text());row=index['arrays'][key];array=np.empty(row['shape'],dtype=row['dtype']);flat=array.reshape(-1)
 for ch in row['chunks']:
  with gzip.open(ch['path'],'rt') as f:data=json.load(f)
  part=flat[ch['flat_start']:ch['flat_stop']]
  if 'data' in data:part[:]=data['data']
  else:part.real=data['real'];part.imag=data['imag']
 return array
