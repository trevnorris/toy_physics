"""Independent finite-difference EM checks and recovery of completed A samples.
Does not rerun any trajectory. All calculations use substrate time t.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from scipy.integrate import quad

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();cfg=json.loads(args.input.read_text());rows=[]
 def emit(test,**kw):
  row=dict(test=test,**kw);rows.append(row);print(json.dumps(row),flush=True)
 x=np.array(cfg['position'],float);v=np.array(cfg['velocity'],float);E=np.array(cfg['E'],float);B=np.array(cfg['B'],float);v2=np.array(cfg['second_velocity'],float)
 A=lambda x,t:.5*np.cross(B,x)-t*E
 for h in cfg['fd_steps']:
  basis=np.eye(3);r=np.linalg.norm(x);n=x/r
  for q in [-1.,1.]:
   lint=lambda y,t:q*np.dot(v,A(y,t))
   grad=np.array([(lint(x+h*ei,0)-lint(x-h*ei,0))/(2*h) for ei in basis]);dp=q*(A(x+h*v,h)-A(x-h*v,-h))/(2*h);f=grad-dp
   target=q*(E+np.cross(v,B))
   U=lambda y:q/(4*np.pi*np.linalg.norm(y))
   fc=np.array([-(U(x+h*ei)-U(x-h*ei))/(2*h) for ei in basis]);coul=q*n/(4*np.pi*r*r)
   emit('finite_difference_force',h=h,q_e=q,EL_force=f.tolist(),lorentz_formula=target.tolist(),lorentz_difference=(f-target).tolist(),Coulomb_gradient_force=fc.tolist(),Coulomb_formula=coul.tolist(),Coulomb_difference=(fc-coul).tolist())
  # Independent scalar radial seed Hessian -> transverse inverse Laplacian kernel.
  seed=lambda y:np.linalg.norm(y)/(8*np.pi)
  hes=np.array([[(seed(x+h*ei+h*ej)-seed(x+h*ei-h*ej)-seed(x-h*ei+h*ej)+seed(x-h*ei-h*ej))/(4*h*h) for ej in basis] for ei in basis]);ker=np.eye(3)/(4*np.pi*r)-hes;closed=(np.eye(3)+np.outer(n,n))/(8*np.pi*r)
  emit('Darwin_fd_kernel',h=h,kernel=ker.tolist(),closed_tensor=closed.tolist(),tensor_difference_norm=float(np.linalg.norm(ker-closed)),L_pair=float(v@ker@v2),closed_pair=float(v@closed@v2))
 # radial electrostatic energy independently integrated rather than only scaling input.
 for radius in [1.,2.,4.,8.]:
  radial=quad(lambda r:4*np.pi*r*r*.5*(1/(4*np.pi*r*r))**2,radius,np.inf,epsabs=1e-13)[0]
  emit('electric_radial_energy',R_e=radius,energy=radial,coefficient_times_radius=radial*radius)
 # Recover A from durable raw stdout after its already-finished integration.
 raw=Path(cfg['lattice_initial_stdout']);original_source=Path(cfg['lattice_initial_source']);data=[json.loads(l) for l in raw.read_text().splitlines() if l.startswith('{')];ss=[r for r in data if r.get('test')=='sample'];post=[r for r in ss if r['t']>=r['T']];tt=np.array([r['t']-r['T'] for r in post]);ez=np.array([r['E_zero'] for r in post]);ea=np.array([r['E_transverse'] for r in post]);mean=lambda arr:float(np.trapz(arr,tt)/(tt[-1]-tt[0]));fit=np.polyfit(tt,[r['zero_displacement_squared'] for r in post],2)
 emit('recovered_A',samples=len(ss),last_time=ss[-1]['t'],T=ss[-1]['T'],post_E_zero=mean(ez),post_E_transverse=mean(ea),post_transverse_over_zero=mean(ea)/mean(ez),drift_quadratic_coefficient=float(fit[0]),twice_mean_zero_energy=2*mean(ez),zero_energy_range=[float(ez.min()),float(ez.max())],max_energy_work_error=max(abs(r['energy_work_error']) for r in ss),final_roll_energy=ss[-1]['E_roll'],scope='A ends with an open edge still attached; bare zero energy includes residual coupled/reactive motion, so full bare projection need not show exact free drift')
 # Keep samples and original source with hashes in durable recovered result.
 record={'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows,'recovered_A_raw_rows':data,'recovered_A_stdout_sha256':hashlib.sha256(raw.read_bytes()).hexdigest(),'recovered_A_source_sha256':hashlib.sha256(original_source.read_bytes()).hexdigest(),'recovered_A_source_snapshot':original_source.read_text()}
 args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(record,indent=2)+'\n')
if __name__=='__main__':main()
