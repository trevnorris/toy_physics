"""Reversible internal-reference bulk, guided light, and explicit mode census.
Angular fields are extra material DOFs of a proposed coherent fluid, not ordinary
superfluid shear. No production states; all frequencies measured in substrate t.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import sympy as s
import mpmath as mp
from scipy.linalg import eigh

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();cfg=json.loads(args.input.read_text());rows=[];mp.mp.dps=40
 def emit(test,**kw):
  r=dict(test=test,**kw);rows.append(r);print(json.dumps(r),flush=True)
 C=mp.mpf(cfg['C']);rho=mp.mpf(cfg['rho']);Ib=mp.mpf(cfg['I_ref']);H=mp.mpf(cfg['H']);w0=mp.sqrt(C/Ib)
 om,CC,II,Db=s.symbols('omega C I_b D_b',positive=True)
 response=CC/(CC-II*om**2-s.I*Db*om);modulus=s.factor(CC*(1-response))
 emit('bulk_action',L_bulk='rho_b dot U_a^2/2 + I_b sum_m dot theta_ma^2/2 - C sum_m(partial_m U_a-theta_ma)^2/2; plus independent coherent phase fluid',internal_solution=str(response),dynamic_modulus=str(modulus),static_modulus=str(s.limit(modulus,om,0)),zero_drag_imaginary_modulus=str(s.simplify(s.im(modulus.subs(Db,0)))),low_frequency_modulus=str(s.series(modulus.subs(Db,0),om,0,5)),static_relaxation='theta_ma=partial_m U_a gives zero minimized angular shear energy',scope='zero positional shear and viscosity are imposed; internal-reference inertia and elastic slip are added constitutive content, not derived from phase coherence')
 def mod(w,D=0):return C*(1-C/(C-Ib*w*w-1j*D*w))
 def F(k,w,h,faces=2,D=0):
  p=mp.sqrt(rho*w*w/C-k*k);beta=mp.sqrt(k*k-rho*w*w/mod(w,D))
  return C*p*mp.tan(p*h/faces)-mod(w,D)*beta
 def mode(w,h,faces=2):
  lo=w*mp.sqrt(rho/C);hi=lo*2
  while mp.re(F(lo,w,h,faces))*mp.re(F(hi,w,h,faces))>0:hi*=2
  fl=mp.re(F(lo,w,h,faces))
  for _ in range(150):
   mid=(lo+hi)/2;fm=mp.re(F(mid,w,h,faces))
   if fl*fm<=0:hi=mid
   else:lo=mid;fl=fm
  k=(lo+hi)/2;fk=mp.re(mp.diff(lambda x:F(x,w,h,faces),k));fw=mp.re(mp.diff(lambda x:F(k,x,h,faces),w));fh=mp.re(mp.diff(lambda x:F(k,w,x,faces),h))
  return k,w/k,-fk/fw,h*fh/(k*fk)
 for rat in cfg['frequency_ratios']:
  w=mp.mpf(str(rat))*w0;k,cp,cg,alpha=mode(w,H);p=mp.sqrt(rho*w*w/C-k*k);beta=mp.sqrt(k*k-rho*w*w/mod(w));fac=C/(C-Ib*w*w)
  core=2*mp.quad(lambda z:abs(mp.cos(p*z))**2,[0,H/2]);grad=2*mp.quad(lambda z:abs(p*mp.sin(p*z))**2,[0,H/2]);tails=abs(mp.cos(p*H/2))**2/mp.re(beta)
  Eb=(rho*w*w*tails+(Ib*w*w*fac**2+C*(1-fac)**2)*(k*k+abs(beta)**2)*tails)/4
  Es=((rho*w*w+C*k*k)*core+C*grad)/4;flux=w*k*(C*core+mp.re(mod(w))*tails)/2
  # Two independent identical polarization blocks; eigenvalues obtained explicitly.
  pol=np.linalg.eigvalsh(np.eye(2)*float(w*w))
  emit('guided',ratio=rat,omega=float(w),k=float(k),c_ph=float(cp),c_g=float(cg),alpha_H=float(alpha),dispersion=float((cp-cg)/cp),dispersion_over_ratio_squared=float((cp-cg)/cp/rat**2),bulk_energy_fraction=float(Eb/(Eb+Es)),energy_speed=float(flux/(Eb+Es)),power_group_residual=float(flux/(Eb+Es)-cg),beta=float(mp.re(beta)),outward_power_per_face=float(mp.re(-1j*w*mod(w)*beta)*abs(mp.cos(p*H/2))**2/2),polarization_eigenvalues=pol.tolist(),fractional_polarization_split=float((pol[1]-pol[0])/pol[0]),traction_residual=float(abs(F(k,w,H))))
  for damping in cfg['damping_ratios']:
   D=mp.mpf(str(damping))*Ib*w0
   kd=mp.findroot(lambda zz:F(zz,w,H,D=D),(k*(1+mp.mpc(0,'1e-5')),k*(1+mp.mpc(0,'2e-5'))))
   loss=4*mp.pi*mp.im(kd)/mp.re(kd)
   emit('loss_control',ratio=rat,D_over_Iomega0=damping,k_real=float(mp.re(kd)),k_imag=float(mp.im(kd)),power_log_loss_per_wavelength=float(loss),power_survival_per_wavelength=float(mp.exp(-loss)),root_residual=float(abs(F(kd,w,H,D=D))),convention='exp(i k x-i omega t)')
 k,cp,cg,alpha=mode(w0*mp.mpf('0.0001'),H)
 cg0=float(cp)
 # Explicit supersolid longitudinal phase/crystal mixing; delta rho eliminated.
 y,chi,rs,rl,la,mu,g=s.symbols('v2 chi rho_s rho_l lambda mu g',positive=True)
 determinant=s.expand((chi*y-rs)*(rl*y-(la+2*mu-chi*g*g))-chi**2*g*g*y)
 val={chi:1,rs:cfg['c_s']**2,rl:1,la:2,mu:1,g:cfg['phase_strain_coupling']}
 roots=sorted(float(s.re(z)) for z in s.nroots(determinant.subs(val)))
 emit('joint_action',brane='-delta_rho dot phi-delta_rho^2/(2 chi)-rho_s |grad phi|^2/2-g delta_rho div u+rho_l dot u^2/2-lambda(div u)^2/2-mu e_ij e_ij+I_W dot W_odd^2/2-K_W|curl W_odd|^2/2+L_eta+L_z0; optional W_even registration sector',scalar_determinant=str(determinant),longitudinal_speeds=[np.sqrt(z) for z in roots],optical_c_gamma=cg0,c_s=cfg['c_s'],c_w=cfg['c_w'],c=cfg['c'],all_couplings='phase-strain g explicit; other allowed mixing set to zero as a test hypothesis; arbitrary mixing within helicity blocks changes eigenvalues, not available helicity representations')
 for idx,root in enumerate(roots):emit('mode',sector='phase-crystal longitudinal '+str(idx),helicities=[0],multiplicity=1,dispersion='omega=c_a k',c_a=np.sqrt(root),speed_over_cgamma=np.sqrt(root)/cg0,linear_source='D_mass and longitudinal stress, depending on source overlap')
 emit('mode',sector='ordinary elastic transverse',helicities=[-1,1],multiplicity=2,dispersion='omega=sqrt(mu/rho_l) k',c_a=1.,speed_over_cgamma=1/cg0,linear_source='transverse divergence of stress; not universal T_munu coupling')
 emit('mode',sector='opposite-face angular light',helicities=[-1,1],multiplicity=2,dispersion='guided omega(k), linear only at low frequency',c_a=cg0,speed_over_cgamma=1.,linear_source='q_e current if the E1 coupling is supplied')
 emit('mode',sector='angular longitudinal',helicities=[0],multiplicity=1,dispersion='omega=0',linear_source='not removed by Maxwell naming; direct open contacts can excite physical null directions')
 emit('mode',sector='mechanical corner completion',helicities=['three internal plaquette roll coordinates; cubic lattice, not exact SO(2) helicity irreps at finite k'],multiplicity=3,dispersion='omega=0',linear_source='contact torque; together with longitudinal edge mode gives four zeros per nonzero k')
 for name,stiff,mass,gap,bend in [('thickness',cfg['T_H'],cfg['I_H'],cfg['K_H'],0),('midpoint',cfg['T_z'],cfg['I_z'],0,cfg['B_z'])]:
  emit('mode',sector=name,helicities=[0],multiplicity=1,dispersion=f'omega^2=({gap}+{stiff} k^2+{bend} k^4)/{mass}',low_k_speed=np.sqrt(stiff/mass) if gap==0 else None,linear_source='normal traction or derivative of mouth energy; independent source law needed')
 emit('mode',sector='common-face angular control',helicities=[-1,0,1],multiplicity=3,dispersion='gapped if independent positive registration is added; absent only under exact counterrotation constraint',linear_source='symmetric face torques',scope='not silently counted as a constrained optical polarization')
 # Full homogeneous 4D bulk U_a(3) + theta_ma(4x3) =15 DOFs.
 # Take q along brane z; numerical stiffness and mass include all references.
 # SO(2) helicity generator on tensor references J_m tensor 1 + 1 tensor J_a.
 J3=np.array([[0,-1j,0],[1j,0,0],[0,0,0]],complex);J4=np.zeros((4,4),complex);J4[:3,:3]=J3
 J=np.zeros((15,15),complex);J[:3,:3]=J3;J[3:,3:]=np.kron(J4,np.eye(3))+np.kron(np.eye(4),J3)
 for kval in cfg['bulk_wave_numbers']:
  mat=np.diag([float(rho)]*3+[float(Ib)]*12);Smat=np.zeros((12,15),complex)
  for m in range(4):
   for a in range(3):
    Smat[3*m+a,a]=1j*kval if m==2 else 0.;Smat[3*m+a,3+3*m+a]=-1
  stiff=float(C)*Smat.conj().T@Smat;ev,V=eigh(stiff,mat);ms=np.diag(np.sqrt(np.diag(mat)));Vm=ms@V
  for target,label in [(0.,'zero'),(float(w0*w0),'internal gap'),(float(w0*w0)+float(C/rho)*kval*kval,'coupled gap')]:
   mask=np.isclose(ev,target,rtol=1e-7,atol=1e-12);basis=Vm[:,mask];hels=np.linalg.eigvalsh(basis.conj().T@J@basis)
   emit('bulk_census',k=kval,branch=label,omega_squared=ev[mask].tolist(),helicities=hels.tolist(),multiplicity=int(mask.sum()),helicity_commutator_norm=float(np.linalg.norm(J@(stiff/np.sqrt(np.outer(np.diag(mat),np.diag(mat))))-(stiff/np.sqrt(np.outer(np.diag(mat),np.diag(mat))))@J)))
 # Displacement strain image at k parallel z has no transverse traceless entry.
 ksym=s.symbols('k',positive=True);ux,uy,uz=s.symbols('ux uy uz');uv=s.Matrix([ux,uy,uz]);kv=s.Matrix([0,0,ksym]);strain=s.I*(kv*uv.T+uv*kv.T)/2
 emit('elastic_TT',strain=[[str(z) for z in strain.row(i)] for i in range(3)],plus=str(s.simplify(strain[0,0]-strain[1,1])),cross=str(strain[0,1]),gate2='no gapless helicity +/-2; dualization cannot add physical phonons',duality_sources=['https://arxiv.org/abs/1711.11044','https://arxiv.org/abs/1804.01536'],dimensional_correction='2D symmetric rank-2 elasticity dual is not automatically the 3D dual; 3D construction uses rank-4 gauge potentials',gate3='independent scalar carrier still propagates and is sourced by D_mass; no screening or flux cancellation in this action')
 args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps({'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows},indent=2)+'\n')
if __name__=='__main__':main()
