#!/usr/bin/env python3
"""New high-mode and mesh refinements for the timelike R3 grid; original spectra are reused unchanged."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh_tridiagonal

def main():
 p=argparse.ArgumentParser();p.add_argument('--epsilon',required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();out={};eps=float(a.epsilon);aa=eps/(1+eps);yc=np.arcsinh(1/np.sqrt(aa));previous=None
 def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
 emit('scope',{'epsilon':a.epsilon,'operator':'Ground-state-factorized tridiagonal Dirichlet discretization of -d_y^2+b_doubleprime/b; b=(1-a^2 sinh(y)^2)/(1+a^2 sinh(y)^2).','positive_modes':2048,'zero_mode':'Exact supplied eigenvalue zero; numerical diagonalization requests only the 2048 positive modes.','purpose':'New high-mode refinements for the R3 continuum spectral density through s/kappa^2=1e6. No completed low-mode run is replayed.','continuum_error':'Mesh differences are estimates, not rigorous continuum bounds. The separate comparison-operator min-max bounds remain the certified envelopes.'})
 for N in [16384,32768,65536]:
  h=2*yc/N;y=np.linspace(-yc,yc,N+1);t=aa*np.sinh(y)**2;b=(1-t)/(1+t);b[0]=0;b[-1]=0;diag=(b[:-2]+b[2:])/(h*h*b[1:-1]);off=np.full(N-2,-1/(h*h));emit('operands_N'+str(N),{'cells':N,'h':h,'diagonal_min':float(diag.min()),'diagonal_max':float(diag.max()),'off_diagonal':float(off[0]),'exact_zero_mode_discretization_residual':float(np.max(np.abs(diag*b[1:-1]+np.r_[0,off*b[1:-2]]+np.r_[off*b[2:-1],0])))})
  vals=eigh_tridiagonal(diag,off,eigvals_only=True,select='i',select_range=(1,2048),lapack_driver='stebz',tol=0.0,check_finite=True);emit('spectrum_N'+str(N),{'lambda_over_kappa2':vals.tolist(),'first_threshold':float(4*vals[0]),'last_threshold':float(4*vals[-1])})
  if previous is not None:emit('refinement_N'+str(N),{'previous_N':N//2,'lambda_differences':(vals-previous).tolist(),'max_abs':float(np.max(np.abs(vals-previous))),'max_relative':float(np.max(np.abs((vals-previous)/vals)))})
  if not np.all(np.isfinite(vals)) or np.any(np.diff(vals)<=0) or vals[0]<=0:raise RuntimeError('Invalid raw high-mode spectrum')
  previous=vals
 emit('coverage',{'new_meshes':[16384,32768,65536],'positive_modes_each':2048,'infinite_tail':'To be completed analytically, never set to zero.'})

if __name__=='__main__':main()
