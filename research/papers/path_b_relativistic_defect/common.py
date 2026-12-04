"""Paper 5 utilities. Historical producer imports are prohibited."""
import argparse,gzip,hashlib,json,os,re
from pathlib import Path
BASE='bd6919ee92966206599d221072aef507c47db816'
ROOT=Path(__file__).resolve().parent
MEAS='evidence/research/pde_ledger_v3/_measurements/'
EPOCH='1796256000'
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for block in iter(lambda:f.read(1048576),b''):h.update(block)
 return h.hexdigest()
def read(path):
 p=Path(path)
 if 'preregistration' in p.name:raise RuntimeError('Preregistration access is forbidden')
 with (gzip.open(p,'rt') if p.suffix=='.gz' else p.open()) as f:return json.load(f)
def write(path,value):
 p=Path(path);p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(value,indent=2,ensure_ascii=True,allow_nan=False)+'\n')
def cli():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();return Path(a.input).resolve(),Path(a.output).resolve()
def guarded():
 if not os.environ.get('S11C_POOLED_GUARD_MANIFEST'):raise RuntimeError('Use the required 2 GiB/64-task pooled guard')
def pointer(obj,path):
 for key in path.strip('/').split('/') if path else []:
  key=key.replace('~1','/').replace('~0','~');obj=obj[int(key)] if isinstance(obj,list) else obj[key]
 return obj
def escape(s):
 for a,b in [('&',r'\&'),('%',r'\%'),('_',r'\_'),('#',r'\#')]:s=s.replace(a,b)
 return s
