"""Immutable B1/B2 readers and B3 result serialization; no replay."""
import gzip,json,hashlib,resource
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from path_b_b2_common import state,profile,selection_summary,encode
BASE='9c444d7ab8e9e00d77bad2e566de4ddaafd8f70c'
B2=Path('research/pde_ledger_v3/_measurements/path_b_stage2_b2_data')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def clean(x):
 if isinstance(x,np.ndarray):return clean(x.tolist())
 if isinstance(x,np.generic):return clean(x.item())
 if isinstance(x,float) and not np.isfinite(x):return {'nonfinite_raw':repr(x)}
 if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
 if isinstance(x,(list,tuple)):return [clean(v) for v in x]
 return x
def emit(path,out):
 out['process_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
 p=Path(path);p.parent.mkdir(parents=True,exist_ok=True);q=p.with_suffix('.tmp');q.write_text(json.dumps(clean(out),indent=2,allow_nan=False)+'\n');q.replace(p)
def read_b2(name):
 p=B2/(name+'.json.gz')
 with gzip.open(p,'rt') as f:return json.load(f)
def saved_gravity():
 rows=[]
 for name in ['gravity_primary','gravity_secondary','gravity_mild']:
  p=B2/(name+'.json.gz')
  for i,row in enumerate(read_b2(name)['rows']):
   if row['status']==0:
    rows.append(dict(row,immutable_source={'path':str(p),'row':i,'sha256':sha(p)}))
 return rows
class RadialSeed:
 def __init__(self,row):
  self.row=row;self.p=np.asarray(row['p']);self.r=np.asarray(row['r']);self.y=np.asarray(row['y_scaled']);self.cs=CubicSpline(self.r,self.y,axis=1)
 def sol(self,r):
  r=np.asarray(r);y=self.cs(np.minimum(r,self.r[-1]));mask=r>self.r[-1]
  if np.any(mask):
   z=r[mask];a=self.row['alpha'];k=self.row['kappa'];Q=self.row['Qp_hat']-self.row['Qm_hat'];D=a*Q*Q/(8*np.pi);M=self.row['M_ADM'];C=a*Q/(4*np.pi);es=self.row['integral_scales']['energy'];qs=self.row['integral_scales']['charge'];F=1-k*(M-D/z)/(4*np.pi*z)
   y[:,mask]=0;y[0,mask]=1;y[6,mask]=C/z;y[7,mask]=-C/z**2;y[8,mask]=(M-D/z)/es;y[9,mask]=.5*np.log(F);y[10,mask]=self.row['Qp_hat']/qs;y[11,mask]=self.row['Qm_hat']/qs;y[12,mask]=(M-2*D/z)/es
  return y
