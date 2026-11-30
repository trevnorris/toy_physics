"""History-sheet action: field identities, endpoint variation and compact shift.
All calculations use substrate t. No production state or Paper-1 writes.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import sympy as s
from scipy.integrate import quad
from scipy.special import erf

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());rows=[]
 def emit(test,**kw):
  row=dict(test=test,**kw);rows.append(row);print(json.dumps(row),flush=True)
 x,y,z,t=s.symbols('x y z t',real=True);coords=(x,y,z);b,eps=s.symbols('b epsilon',positive=True)
 W=s.Matrix([s.Function('W'+str(i))(x,y,z,t) for i in range(3)]);Ds=s.Matrix([s.Function('S'+str(i))(x,y,z,t) for i in range(3)])
 curl=lambda A:s.Matrix([s.diff(A[2],y)-s.diff(A[1],z),s.diff(A[0],z)-s.diff(A[2],x),s.diff(A[1],x)-s.diff(A[0],y)])
 div=lambda A:sum(s.diff(A[i],coords[i]) for i in range(3))
 D=curl(W)+Ds;H=s.diff(W,t);B=b*H;E=D/eps;L=b*H.dot(H)/2-D.dot(D)/(2*eps)
 EL=s.Matrix([s.diff(s.diff(L,s.diff(W[i],t)),t)+sum(s.diff(s.diff(L,s.diff(W[i],c)),c) for c in coords)-s.diff(L,W[i]) for i in range(3)])
 emit('field_variation',EL=[str(s.simplify(v)) for v in EL],Faraday_EL_difference=[str(s.simplify(v)) for v in EL-(s.diff(B,t)+curl(E))],Ampere_identity=[str(s.simplify(v)) for v in curl(H)-(-s.diff(Ds,t)+s.diff(D,t))],Gauss_identity=str(s.simplify(div(D)-div(Ds))),magnetic_Gauss='div B is conserved by Faraday; initial div B=0 remains a separate condition',c_gamma_squared='1/(epsilon*b)')
 # Pure history gauge admits only sheet changes compatible with the fixed current.
 wd=s.Matrix(s.symbols('Wd0:3'));ld=s.Matrix(s.symbols('Ld0:3'));delta=s.expand(b*((wd-ld).dot(wd-ld)-wd.dot(wd))/2)
 emit('sheet_relabeling',delta_L=str(delta),D_EM_change='0',B_change=['-b*Lambda_dot_'+str(i) for i in range(3)],current_change='-curl Lambda_dot',residual_same_field_same_current_symmetry='time-independent Lambda (up to separately constrained longitudinal components); arbitrary time-dependent Lambda is not a symmetry of the written temporal-gauge action',scope='No extra temporal sheet field or scalar potential has been inserted')
 # Derive the current displacement identity in distributions using a smooth test rho.
 rho=s.Function('f')(x,y,z,t);v=s.Matrix(s.symbols('v0:3'));xi=s.Matrix([s.Function('xi'+str(i))(t) for i in range(3)]);xi_dot=s.diff(xi,t)
 dr=-sum(xi[i]*s.diff(rho,coords[i]) for i in range(3));dj=rho*xi_dot+v*dr;pt=rho*xi
 residual=dj-s.diff(pt,t)-curl(rho*xi.cross(v));residual=residual.subs(s.diff(rho,t),-sum(v[i]*s.diff(rho,coords[i]) for i in range(3)))
 emit('worldline_current_variation',identity='delta j = partial_t(q delta X f) + curl(q delta X cross v f)',residual=[str(s.simplify(r)) for r in residual],history_variation='delta D_string=-q delta X f-curl Lambda_history; Lambda_history(t)=integral_0^t q delta X cross v f ds, delta X(0)=0',fixed_W_endpoint_force='q[E+v cross (B(t)-B(tf))]',physical_D_endpoint='delta D_EM(tf)=0 implies delta W(tf)=Lambda_history(tf) modulo curl-free directions, when delta X(tf)=0',field_endpoint_term='integral B(tf).delta W(tf) = integral q delta X.[v cross B(tf)] dt',result_with_physical_endpoint='q(E+v cross B)',obligation='endpoint variational ensemble must be stated; fixed W endpoints give a different, future-boundary-dependent force')
 # A vacuum plane wave; finite Gaussian test charge is evaluated at leading order q.
 tf=cfg['t_final'];q=cfg['test_charge'];sigma=cfg['sigma'];fac=np.exp(-sigma*sigma/2);vel=np.array([.2,.15,0.]);start=np.array([.4,.2,0.]);direction=np.array([1.,.3,0.])
 eta=lambda tt:direction*np.sin(np.pi*tt/tf)**2
 etad=lambda tt:direction*np.pi/tf*np.sin(2*np.pi*tt/tf)
 def interaction(alpha):
  return -q*fac*quad(lambda tt:(vel[1]+alpha*etad(tt)[1])*np.cos(start[0]+vel[0]*tt+alpha*eta(tt)[0])*(np.sin(tf)-np.sin(tt)),0,tf,epsabs=1e-13)[0]
 def field(tt,terminal=False):
  xx=start[0]+vel[0]*tt
  ee=np.array([0.,-fac*np.cos(xx)*np.cos(tt),0.]);bb=np.array([0.,0.,-fac*np.sin(xx)*np.sin(tf if terminal else tt)])
  return ee,bb
 fbare=quad(lambda tt:q*np.dot(eta(tt),field(tt)[0]+np.cross(vel,field(tt)[1]-field(tt,True)[1])),0,tf,epsabs=1e-13)[0]
 boundary=quad(lambda tt:q*np.dot(eta(tt),np.cross(vel,field(tt,True)[1])),0,tf,epsabs=1e-13)[0]
 lorentz=quad(lambda tt:q*np.dot(eta(tt),field(tt)[0]+np.cross(vel,field(tt)[1])),0,tf,epsabs=1e-13)[0]
 for h in cfg['variation_steps']:
  fd=(interaction(h)-interaction(-h))/(2*h)
  emit('worldline_FD',h=h,raw_action_derivative=fd,fixed_W_force_integral=fbare,endpoint_term=boundary,with_endpoint=fd+boundary,Lorentz_work_integral=lorentz,raw_difference=fd-fbare,completed_difference=fd+boundary-lorentz,scope='vacuum-wave finite-Gaussian test-charge variation at linear order in q; not a self-consistent two-body run')
 for amp in cfg['gauge_amplitudes']:
  dS=quad(lambda tt:.5*(amp*np.pi/tf*np.sin(2*np.pi*tt/tf))**2,0,tf,epsabs=1e-13)[0]
  emit('time_dependent_sheet_control',Lambda_amplitude=amp,action_change_per_unit_spatial_norm=dS,physical_D_change=0.,scope='W initially zero; Lambda vanishes at both temporal endpoints but changes B and generally j, so not an admissible same-current gauge relabeling')
 # Charge q0 is flux in dimensionless lattice units; this is a geometric sheet test.
 for R in cfg['widths']:
  shift=cfg['compact_charge']*erf(1/(2*np.sqrt(2)*R))**3
  K=cfg['spring_K'];energy=4*K*(1-np.cos(shift/4));cut=4*K*(1-np.cos(np.pi/4))
  emit('Peierls_sheet_shift',sigma=R,q_flux=cfg['compact_charge'],maximum_cell_integrated_history_flux_shift=shift,shift_over_pi=shift/np.pi,principal_branch_energy=energy,cut_energy_at_pi=cut,small_angle_energy=K*shift*shift/8,definition='one-cell translation through a face; exact Gaussian face/time integral; maximum attained with face and displacement centered on source',scope='increment of history flux, not full relaxed barrier or proof of permanent compact-string invisibility')
 a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps({'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows},indent=2)+'\n')
if __name__=='__main__':main()
