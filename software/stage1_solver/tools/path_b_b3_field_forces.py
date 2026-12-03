#!/usr/bin/env python3
"""Independent field-level Lorentz-force diagnostics on saved initial 3D data.
Computes rho E and J cross B separately from the measured gauge-covariant fields.
No trajectories are evolved, and no force is assigned to a defect as input.
"""
import argparse,json
from pathlib import Path
import numpy as np
from path_b_b3_common import BASE,emit,clean
from path_b_b3_cartesian import inner,sl,PAIRS
ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());root=Path(cfg['root']);out={'base_commit':BASE,'physics_target_assertions':0,'rows':[]}
for path in sorted(root.glob('3d_pair_*.json')):
 row=json.loads(path.read_text());c=row['config']['lattice'];h=c['h'];source=Path(row['initial_fields']);E=[];J=[];B=[None]*3
 with np.load(source) as data:
  psi=data['psi'];p=data['p'];theta=[data['theta_'+a] for a in 'xyz'];n=psi.shape[1];q=-2*np.imag(psi.conj()*p)/h**3;charge=q[0]-q[1]
  for i,axis in enumerate('xyz'):
   e=data['e_'+axis][inner(i)];E.append(.01*(e[sl(i,1,None)]+e[sl(i,None,-1)])/(2*h*h));current=np.zeros_like(charge)
   for si,s in enumerate([1,-1]):
    pe=np.pad(psi[si],[(1,1)]*3);left=[slice(1,-1)]*3;right=list(left);left[i]=slice(None,-1);right[i]=slice(1,None);left=pe[tuple(left)];right=pe[tuple(right)];U=np.exp(1j*s*theta[i][inner(i)]);D=((U*right)[sl(i,1,None)]-(U.conj()*left)[sl(i,None,-1)])/(2*h);current+=2*s*np.imag(psi[si].conj()*D)
   J.append(current)
  for i,j in PAIRS:
   curl=theta[i][sl(j,None,-1)]+theta[j][sl(i,1,None)]-theta[i][sl(j,1,None)]-theta[j][sl(i,None,-1)];k=3-i-j;curl=curl[sl(k,1,-1)];curl=(curl[sl(i,None,-1)]+curl[sl(i,1,None)])/2;curl=(curl[sl(j,None,-1)]+curl[sl(j,1,None)])/2;B[k]=(1 if (i,j)==(0,2) else -1)*curl/h**2
  coord=(np.arange(n)-n/2+.5)*h;records=[]
  for side in [-1,1]:
   mask=side*coord[:,None,None]>0;electric=[float(h**3*np.sum(mask*charge*e)) for e in E];magnetic=[float(h**3*np.sum(mask*(J[(i+1)%3]*B[(i+2)%3]-J[(i+2)%3]*B[(i+1)%3]))) for i in range(3)];records.append({'side':side,'Q_net':float(h**3*np.sum(mask*charge)),'electric_force':electric,'magnetic_force':magnetic,'total_Lorentz_force':np.asarray(electric)+magnetic})
  record={'name':path.stem,'source_fields':str(source),'lattice':c,'partitions':records,'electric_energy_node_quadrature':float(h**3*sum(np.sum(e*e) for e in E)/(2*.01)),'magnetic_energy_node_quadrature':float(h**3*sum(np.sum(b*b) for b in B)/(2*.01)),'note':'Independent node-centered force quadrature, distinct from staggered Hamiltonian energies; grid and box variants retain discretization and boundary effects.'};out['rows'].append(record);emit(args.output,out);print(json.dumps(clean(record)),flush=True)
