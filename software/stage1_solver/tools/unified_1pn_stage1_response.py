"""Boost-action, constitutive and source-identity reductions; no target assertions."""
import argparse,json,hashlib
from pathlib import Path
import sympy as s

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();c=json.loads(a.input.read_text());rows=[]
 def emit(test,**kw):
  z={'test':test,**kw};rows.append(z);print(json.dumps(z),flush=True)
 k,chi,d,w2,wv,nw,nv,v2=s.symbols('kappa chi delta w2 w_dot_v n_dot_w n_dot_v v2',real=True)
 # chi=c^2/c_s^2, delta=(m2-m1)/(m1+m2), n relative direction.
 boosted=(k+1)*(w2+d*wv)+(chi-1)*(w2-nw*nw+d*(wv-nw*nv))/2
 emit('preferred_frame_action_difference',Delta_L_over_Gm1m2_over_rc2=str(s.expand(boosted)),isotropic_w2=str(s.diff(boosted,w2)),anisotropic_nw2=str(s.diff(boosted,nw,2)/2),w_dot_v=str(s.diff(boosted,wv)),scope='S2 minus Lorentz-covariant S1, after v1=w+(m2/M)v, v2=w-(m1/M)v; rest-only terms removed. These are action coefficients, not fitted metric alpha1/alpha2. chi=c^2/c_s^2.')
 for kap in c['kappa_scan']:
  emit('preferred_frame_action_scan',kappa=kap,cs_over_c=1.,isotropic_w2_coefficient=kap+1,anisotropic_nw2_coefficient=0.,boost_potential_fraction=(kap+1)*c['w']**2)
 chi_control=1/c['cs_control']**2
 emit('speed_mismatch',cs_over_c=c['cs_control'],chi=chi_control,kappa=-1,isotropic_w2_coefficient=(chi_control-1)/2,anisotropic_nw2_coefficient=-(chi_control-1)/2)
 v,ph,m,cc=s.symbols('v phi m c',real=True);S1=-m*cc**2*(1+ph/cc**2)*s.sqrt(1-v*v/cc**2)
 emit('S1_particle_expansion',L=str(s.series(S1,v,0,5)),scope='Keep phi=O(v^2) in PN counting: the phi*v^4 term is 2PN. Comparing the retained phi*v^2 term to -m(1+kappa*v^2/2c^2)phi gives kappa=-1.')
 K,U=s.symbols('K_int U_E');virial=2*K+U;massenergy=K+U
 emit('closed_composite_trace',total_energy_shift=str(massenergy),stress_virial=str(virial),trace_energy_shift=str(massenergy-virial),on_shell_trace_shift=str(s.simplify((massenergy-virial).subs(U,-2*K))),on_shell_energy_shift=str(massenergy.subs(U,-2*K)),scope='Coulomb-bound nonrelativistic example, 2K+U_E=0, including fields and supports. A container with external applied loads needs their stresses/boundary flux too. Exact stationary generalization follows from the integrated conserved stress identity, not this two-term toy alone.')
 emit('S2_composition_scope',kinetic_source_difference='(kappa_sub-1) K_internal/c^2 before supporting-stress closure',stationary_mass_parameter='m_a is supplied total isolated mass in the point action',EM_WEP='No internal EM/support action specified for kappa != -1; treating m_a as total binding-inclusive mass imposes static universality but does not derive composition-independent kinetic coupling.',t_conv='Delta(phi) has L^2/T. Ram pressure/rho has L^2/T^2. Relating them requires a conversion-response time t_conv and an independently measured coefficient; kappa_sub is not fixed by Bernoulli pressure alone.')
 alpha=s.Rational(c['alpha_H']);u=s.symbols('u',nonnegative=True);b1=2/alpha;b2=4/alpha**2-s.Rational(15,4)/alpha
 hh=1-b1*u+b2*u*u;n=s.sqrt(1-2*alpha+2*alpha/hh)
 emit('optical_series',index_series=str(s.series(n,u,0,3)),linear_thickness_index_coefficient=str(4/alpha-2),matched_beta1=str(b1),matched_beta2=str(b2),scope='Low-frequency local guide law. Matching this index does not set A or a physical clock law.')
 out={'base_commit':c['base_commit'],'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),'config':c,'rows':rows};a.output.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
