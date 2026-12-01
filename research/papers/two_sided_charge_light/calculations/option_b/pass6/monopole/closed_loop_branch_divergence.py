#!/usr/bin/env python3
"""Resolve branch attribution of the already-completed closed-loop final velocity."""
import argparse,hashlib,json,sys
from pathlib import Path
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(ROOT/'evidence/software/stage1_solver/tools'))
import numpy as np
from mouth_torsion_power import MASS,SPRING,spring_rows
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
if a.output.exists():raise SystemExit('Existing output: no replay')
d=json.loads(a.input.read_text());n=d['side'];v=np.array(d['edge_and_corner_velocity']).reshape(n,n,n,15);nc=n**3
ks=2*np.pi*np.fft.fftfreq(n);kv=np.stack(np.meshgrid(ks,ks,ks,indexing='ij'),axis=-1).reshape(-1,3)
mats=np.array([spring_rows(k)[0]/np.sqrt(MASS) for k in kv]);dyn=SPRING*np.swapaxes(mats.conj(),1,2)@mats;del mats
ev,Q=np.linalg.eigh(dyn);del dyn;zero=ev<1e-9;ac=np.zeros_like(zero)
for j in range(1,nc):ac[j,np.flatnonzero(~zero[j])[:2]]=True
fy=np.fft.fftn(v*np.sqrt(MASS),axes=(0,1,2),norm='ortho').reshape(nc,15);vc=np.einsum('nij,ni->nj',Q.conj(),fy)
symbol=1-np.exp(-1j*kv);rows={}
full=np.sum(symbol*fy[:,:3]/np.sqrt(MASS[:3]),axis=1)
for name,mask in [('bare_null',zero),('acoustic',ac),('gapped',~(zero|ac))]:
 mode=np.einsum('nij,nj->ni',Q,np.where(mask,vc,0))
 dv=np.sum(symbol*mode[:,:3]/np.sqrt(MASS[:3]),axis=1)
 rows[name]=dict(divergence_l2=float(np.linalg.norm(dv)),ratio_to_full_divergence=float(np.linalg.norm(dv)/np.linalg.norm(full)),real_inner_product_with_full=float(np.vdot(full,dv).real),kinetic_energy=float(.5*np.sum(abs(vc[mask])**2)),minimum_frequency=float(np.sqrt(np.maximum(ev[mask],0).min())),maximum_frequency=float(np.sqrt(np.maximum(ev[mask],0).max())))
out=dict(status='completed',authorship='Author-written Pass 6 diagnostic of a preserved Pass 4 final state; no evolution',source_sha256=sha(__file__),input_sha256={str(a.input.resolve().relative_to(ROOT)):sha(a.input)},time=d['time'],full_divergence_l2=float(np.linalg.norm(full)),branches=rows,limitation='One final-time sample, not the post-drive time mean. Divergence norms are not orthogonal energy components; interference can occur. Full 32^3 Fourier diagonalization; no mode projected from an evolution.')
print(json.dumps(out),flush=True);a.output.write_text(json.dumps(out,indent=2)+'\n')
