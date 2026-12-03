"""B2 immutable B1 input reader and serialization; never replays B1."""
import gzip,json,resource,hashlib
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline

BASE='645cfd8639bcbb47b545465717b967dee47261d7'
B1=Path('research/pde_ledger_v3/_measurements/path_b_stage1_b1_data')
SELECTION={
 'neutral':('seed',0), 'charged':('charged_up',0),
 'high_em':('charged_core',3), 'partial':('partial',1),
 'secondary_neutral':('secondary_down',0),
 'secondary_charged':('secondary_charged_up',0)}
def encode(x):
 if isinstance(x,np.ndarray):return x.tolist()
 if isinstance(x,np.generic):return x.item()
 raise TypeError(type(x).__name__)
def emit(path,out):
 out['process_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
 path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
 tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(out,default=encode,indent=2)+'\n');tmp.replace(path)
def read_b1(name):
 with gzip.open(B1/(name+'.json.gz'),'rt') as f:return json.load(f)
def state(name):
 file,index=SELECTION[name];row=read_b1(file)['rows'][index]
 row['state_id']=name;row['source']={'path':str(B1/(file+'.json.gz')),'row':index,
  'sha256':hashlib.sha256((B1/(file+'.json.gz')).read_bytes()).hexdigest()}
 return row
def profile(row,r):
 rr=np.asarray(row['r']);yy=np.asarray(row['y']);r=np.asarray(r)
 vals=[]
 for j in [0,2,4,6]:
  cs=CubicHermiteSpline(rr,yy[j],yy[j+1]);v=cs(np.minimum(r,rr[-1]));d=cs(np.minimum(r,rr[-1]),1)
  if j==6:
   v=np.where(r>rr[-1],yy[j,-1]*rr[-1]/np.maximum(r,1e-100),v)
   d=np.where(r>rr[-1],-yy[j,-1]*rr[-1]/np.maximum(r,1e-100)**2,d)
  else:
   v=np.where(r>rr[-1],1. if j==0 else 0.,v);d=np.where(r>rr[-1],0.,d)
  vals.extend([v,d])
 return np.asarray(vals)
def selection_summary(row):
 return {k:v for k,v in row.items() if k not in ('r','y')}
