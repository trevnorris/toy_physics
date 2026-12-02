"""Deterministic package utilities; no imports from historical evidence."""
import argparse, hashlib, json, os, re
from pathlib import Path
BASE='185ad1a739e1005c70c2924758ba561adf6e4a87'
ROOT=Path(__file__).resolve().parent
MEAS='evidence/research/pde_ledger_v3/_measurements/'
def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path): return json.loads(Path(path).read_text())
def write(path,value):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,indent=2,ensure_ascii=True,allow_nan=False)+'\n')
def cli():
    p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True)
    a=p.parse_args();return Path(a.input).resolve(),Path(a.output).resolve()
def pointer(obj,path):
    for key in path.strip('/').split('/') if path else []:
        key=key.replace('~1','/').replace('~0','~');obj=obj[int(key)] if isinstance(obj,list) else obj[key]
    return obj
def measurement(stem):return read(ROOT/MEAS/('paper4_stage1'+stem+'.json'))
def guarded():
    if not os.environ.get('S11C_POOLED_GUARD_MANIFEST'):
        raise RuntimeError('Run this script inside scripts/s11c_guarded_run.py --pool ... --memory-gib 2')
def escape(s):
    for a,b in [('&',r'\&'),('%',r'\%'),('_',r'\_'),('#',r'\#')]:s=s.replace(a,b)
    s=re.sub(r'\^(-?\d+|[A-Za-z])',lambda m:r'\textsuperscript{'+m[1]+'}',s)
    s=s.replace('<<',r'\ensuremath{\ll}').replace('<',r'\textless{}').replace('>',r'\textgreater{}')
    return s
